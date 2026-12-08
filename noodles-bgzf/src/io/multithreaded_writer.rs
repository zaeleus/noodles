//! Multithreaded BGZF writer.

mod builder;

use std::{
    io::{self, Write},
    mem,
    num::NonZero,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};

pub use self::builder::Builder;
use super::{
    ReorderReceiver,
    writer::{BGZF_EOF, CompressionLevelImpl, MAX_BUF_SIZE},
};
use crate::deflate::Encoder;

type DeflateTx = Sender<(usize, Buffer)>;
type DeflateRx = Receiver<(usize, Buffer)>;
type DoneTx = Sender<(usize, io::Result<Buffer>)>;
type RecycleTx = Sender<Buffer>;
type RecycleRx = Receiver<Buffer>;

const NON_WORKER_COUNT: usize = 2;

enum State<W> {
    Paused(W),
    Running {
        writer_handle: JoinHandle<(W, io::Result<()>)>,
        deflater_handles: Vec<JoinHandle<()>>,
        deflate_tx: DeflateTx,
        recycle_rx: RecycleRx,
        next_id: usize,
    },
    Finished(W),
    Errored(W),
    Done,
}

struct Buffer {
    src: Vec<u8>,
    dst: Vec<u8>,
    crc32: u32,
}

impl Default for Buffer {
    fn default() -> Self {
        Self {
            src: Vec::with_capacity(MAX_BUF_SIZE),
            dst: Vec::new(),
            crc32: 0,
        }
    }
}

/// A multithreaded BGZF writer.
///
/// This is much more basic than [`super::Writer`] but uses a thread pool to compress block data.
pub struct MultithreadedWriter<W>
where
    W: Write + Send + 'static,
{
    state: State<W>,
    worker_count: NonZero<usize>,
    buffer: Buffer,
    compression_level: CompressionLevelImpl,
}

impl<W> MultithreadedWriter<W>
where
    W: Write + Send + 'static,
{
    /// Creates a multithreaded BGZF writer with a default worker count.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let writer = bgzf::io::MultithreadedWriter::new(io::sink());
    /// ```
    pub fn new(inner: W) -> Self {
        Self::with_worker_count(NonZero::<usize>::MIN, inner)
    }

    /// Creates a multithreaded BGZF writer with a worker count.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use std::num::NonZero;
    /// use noodles_bgzf as bgzf;
    /// let writer = bgzf::io::MultithreadedWriter::with_worker_count(
    ///     NonZero::<usize>::MIN,
    ///     io::sink(),
    /// );
    /// ```
    pub fn with_worker_count(worker_count: NonZero<usize>, inner: W) -> Self {
        Builder::default()
            .set_worker_count(worker_count)
            .build_from_writer(inner)
    }

    /// Returns the underlying writer.
    ///
    /// This does not finish the output stream. Buffered data is discarded, and the final BGZF EOF
    /// block is not appeneded. Use [`Self::try_finish`] or [`Self::finish`] to finish the output
    /// stream first.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let writer = bgzf::io::MultithreadedWriter::new(io::sink());
    /// let inner = writer.into_inner();
    /// ```
    pub fn into_inner(mut self) -> W {
        let state = mem::replace(&mut self.state, State::Done);

        match state {
            State::Paused(inner) | State::Finished(inner) | State::Errored(inner) => inner,
            State::Running {
                writer_handle,
                deflater_handles,
                deflate_tx,
                recycle_rx,
                ..
            } => {
                drop(deflate_tx);
                drop(recycle_rx);

                let (inner, _) = writer_handle.join().unwrap();

                for handle in deflater_handles {
                    handle.join().unwrap();
                }

                inner
            }
            State::Done => unreachable!(),
        }
    }

    /// Attempts to finish the output stream by flushing any remaining buffers.
    ///
    /// This then appends the final BGZF EOF block.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let mut writer = bgzf::io::MultithreadedWriter::new(io::sink());
    /// writer.try_finish()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn try_finish(&mut self) -> io::Result<()> {
        match self.state {
            State::Paused(_) | State::Running { .. } => {}
            State::Finished(_) => return Ok(()),
            State::Errored(_) => return Err(writer_errored()),
            State::Done => unreachable!(),
        }

        self.flush()?;
        self.pause()?;

        let State::Paused(mut inner) = mem::replace(&mut self.state, State::Done) else {
            unreachable!();
        };

        match inner.write_all(&BGZF_EOF) {
            Ok(()) => {
                self.state = State::Finished(inner);
                Ok(())
            }
            Err(e) => {
                self.state = State::Errored(inner);
                Err(e)
            }
        }
    }

    /// Returns the underlying writer after finishing the output stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let writer = bgzf::io::MultithreadedWriter::new(io::sink());
    /// writer.finish()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn finish(mut self) -> io::Result<W> {
        self.try_finish()?;
        Ok(self.into_inner())
    }

    fn resume(&mut self) {
        if matches!(self.state, State::Running { .. }) {
            return;
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Paused(inner) = state else {
            unreachable!();
        };

        let buffer_count = self.worker_count.get() + NON_WORKER_COUNT;

        let (deflate_tx, deflate_rx) = crossbeam_channel::bounded(buffer_count);
        let (done_tx, done_rx) = crossbeam_channel::bounded(buffer_count);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded(buffer_count);

        for _ in 0..buffer_count {
            recycle_tx.send(Buffer::default()).unwrap();
        }

        let reorder_rx = ReorderReceiver::new(done_rx, buffer_count);
        let writer_handle = spawn_writer(inner, reorder_rx, recycle_tx);

        let deflater_handles = spawn_deflaters(
            self.worker_count,
            self.compression_level,
            deflate_rx,
            done_tx,
        );

        self.state = State::Running {
            writer_handle,
            deflater_handles,
            deflate_tx,
            recycle_rx,
            next_id: 0,
        };
    }

    fn pause(&mut self) -> io::Result<()> {
        if matches!(self.state, State::Paused(_)) {
            return Ok(());
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Running {
            writer_handle,
            deflater_handles,
            deflate_tx,
            recycle_rx,
            ..
        } = state
        else {
            unreachable!();
        };

        drop(deflate_tx);
        drop(recycle_rx);

        let (inner, result) = writer_handle.join().unwrap();

        for handle in deflater_handles {
            handle.join().unwrap();
        }

        match result {
            Ok(()) => {
                self.state = State::Paused(inner);
                Ok(())
            }
            Err(e) => {
                self.state = State::Errored(inner);
                Err(e)
            }
        }
    }

    fn remaining(&self) -> usize {
        MAX_BUF_SIZE - self.buffer.src.len()
    }

    fn has_remaining(&self) -> bool {
        self.buffer.src.len() < MAX_BUF_SIZE
    }

    fn send(&mut self) -> io::Result<()> {
        self.resume();

        let State::Running {
            deflate_tx,
            recycle_rx,
            next_id,
            ..
        } = &mut self.state
        else {
            unreachable!();
        };

        let Ok(mut next_buffer) = recycle_rx.recv() else {
            return self.pause();
        };

        next_buffer.src.clear();

        let id = *next_id;
        *next_id += 1;

        let buffer = mem::replace(&mut self.buffer, next_buffer);

        if deflate_tx.send((id, buffer)).is_err() {
            return self.pause();
        }

        Ok(())
    }
}

impl<W> Drop for MultithreadedWriter<W>
where
    W: Write + Send + 'static,
{
    fn drop(&mut self) {
        if matches!(self.state, State::Running { .. } | State::Paused(_)) {
            let _ = self.try_finish();
        }
    }
}

impl<W> Write for MultithreadedWriter<W>
where
    W: Write + Send + 'static,
{
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self.state {
            State::Paused(_) | State::Running { .. } => {}
            State::Finished(_) => return Err(writer_finished()),
            State::Errored(_) => return Err(writer_errored()),
            State::Done => unreachable!(),
        }

        let amt = self.remaining().min(buf.len());
        self.buffer.src.extend_from_slice(&buf[..amt]);

        if !self.has_remaining() {
            self.flush()?;
        }

        Ok(amt)
    }

    fn flush(&mut self) -> io::Result<()> {
        match self.state {
            State::Paused(_) | State::Running { .. } => {}
            State::Finished(_) => return Ok(()),
            State::Errored(_) => return Err(writer_errored()),
            State::Done => unreachable!(),
        }

        if self.buffer.src.is_empty() {
            Ok(())
        } else {
            self.send()
        }
    }
}

fn spawn_writer<W>(
    mut writer: W,
    reorder_rx: ReorderReceiver<Buffer>,
    recycle_tx: RecycleTx,
) -> JoinHandle<(W, io::Result<()>)>
where
    W: Write + Send + 'static,
{
    thread::spawn(move || {
        let result = write_frames(&mut writer, reorder_rx, recycle_tx);
        (writer, result)
    })
}

fn write_frames<W>(
    writer: &mut W,
    mut reorder_rx: ReorderReceiver<Buffer>,
    recycle_tx: RecycleTx,
) -> io::Result<()>
where
    W: Write,
{
    use super::writer::write_frame;

    while let Some(buffer) = reorder_rx.recv()? {
        write_frame(writer, &buffer.dst, buffer.crc32, buffer.src.len())?;
        let _ = recycle_tx.send(buffer);
    }

    Ok(())
}

fn spawn_deflaters(
    worker_count: NonZero<usize>,
    compression_level: CompressionLevelImpl,
    deflate_rx: DeflateRx,
    done_tx: DoneTx,
) -> Vec<JoinHandle<()>> {
    (0..worker_count.get())
        .map(|_| {
            let deflate_rx = deflate_rx.clone();
            let done_tx = done_tx.clone();

            thread::spawn(move || {
                let mut encoder = Encoder::new(compression_level);

                while let Ok((id, mut buffer)) = deflate_rx.recv() {
                    let result = encoder.encode(&buffer.src, &mut buffer.dst).map(|crc32| {
                        buffer.crc32 = crc32;
                        buffer
                    });

                    if done_tx.send((id, result)).is_err() {
                        break;
                    }
                }
            })
        })
        .collect()
}

fn writer_finished() -> io::Error {
    io::Error::other("writer finished")
}

fn writer_errored() -> io::Error {
    io::Error::other("writer errored")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_try_finish() -> io::Result<()> {
        let mut writer = MultithreadedWriter::new(Vec::new());
        writer.write_all(b"noodles")?;

        writer.try_finish()?;
        assert!(writer.try_finish().is_ok());

        assert!(writer.write_all(b"bgzf").is_err());

        let compressed_data = writer.finish()?;
        assert!(compressed_data.ends_with(&BGZF_EOF));

        Ok(())
    }
}
