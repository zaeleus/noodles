//! Multithreaded BGZF writer.

mod builder;
mod logical_position;
mod position_resolver;

use std::{
    io::{self, Write},
    mem,
    num::NonZero,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};

use self::position_resolver::PositionResolver;
pub use self::{builder::Builder, logical_position::LogicalPosition};
use super::{
    ReorderReceiver, ThreadPool,
    thread_pool::Job,
    writer::{BGZF_EOF, CompressionLevelImpl, MAX_BUF_SIZE},
};
use crate::{VirtualPosition, deflate::Encoder};

pub(super) type DoneTx = Sender<(usize, io::Result<Buffer>)>;
type RecycleTx = Sender<Buffer>;
type RecycleRx = Receiver<Buffer>;
type BlockSizeTx = Sender<usize>;

enum State<W> {
    Paused(W),
    Running {
        writer_handle: JoinHandle<(W, io::Result<()>)>,
        done_tx: DoneTx,
        recycle_rx: RecycleRx,
    },
    Finished(W),
    Errored(W),
    Done,
}

pub(super) struct Buffer {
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
    pool: ThreadPool,
    state: State<W>,
    buffer: Buffer,
    next_id: usize,
    block_size_tx: Option<BlockSizeTx>,
    position_resolver: Option<PositionResolver>,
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
                done_tx,
                recycle_rx,
            } => {
                drop(done_tx);
                drop(recycle_rx);

                let (inner, _) = writer_handle.join().unwrap();

                inner
            }
            State::Done => unreachable!(),
        }
    }

    /// Returns the current logical position of the stream.
    ///
    /// Use [`Self::resolve_virtual_position`] for the corresponding [`VirtualPosition`] after the
    /// block is compressed and written.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf::{self as bgzf, io::multithreaded_writer::LogicalPosition};
    /// let writer = bgzf::io::MultithreadedWriter::new(io::sink());
    /// let position = writer.logical_position();
    /// ```
    pub fn logical_position(&self) -> LogicalPosition {
        // SAFETY: `self.buffer.src.len() <= MAX_BUF_SIZE <= u16::MAX`.
        let uncompressed_position = self.buffer.src.len() as u16;
        LogicalPosition::new(self.next_id, uncompressed_position)
    }

    /// Resolves a logical position to a virtual position, if available.
    ///
    /// Positions must be resolved in ascending order.
    ///
    /// This returns `None` if position tracking is disabled; the virtual position is not ready to
    /// be resolved, i.e., the block has not yet been compressed and written; or an earlier position
    /// was already discarded.
    ///
    /// # Panics
    ///
    /// This panics if the stream flushed >= 256 TiB of compressed data.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io::{self, Write};
    /// use noodles_bgzf as bgzf;
    ///
    /// let mut writer = bgzf::io::multithreaded_writer::Builder::default()
    ///     .track_positions(true)
    ///     .build_from_writer(io::sink());
    ///
    /// writer.write_all(b"noodles")?;
    ///
    /// let position = writer.logical_position();
    ///
    /// writer.try_finish()?;
    ///
    /// assert_eq!(
    ///     writer.resolve_virtual_position(position),
    ///     bgzf::VirtualPosition::new(0, 7)
    /// );
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn resolve_virtual_position(
        &mut self,
        position: LogicalPosition,
    ) -> Option<VirtualPosition> {
        self.position_resolver
            .as_mut()
            .and_then(|resolver| resolver.resolve(position))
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
                if let Some(tx) = self.block_size_tx.take() {
                    let _ = tx.send(BGZF_EOF.len());
                }

                self.next_id += 1;
                self.state = State::Finished(inner);

                Ok(())
            }
            Err(e) => {
                self.block_size_tx.take();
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

        let worker_count = self.pool.worker_count().get();
        let buffer_count = worker_count * 2;

        let (done_tx, done_rx) = crossbeam_channel::bounded(buffer_count);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded(buffer_count);

        for _ in 0..buffer_count {
            recycle_tx.send(Buffer::default()).unwrap();
        }

        let reorder_rx = ReorderReceiver::new(done_rx, buffer_count);
        let writer_handle = spawn_writer(inner, reorder_rx, recycle_tx, self.block_size_tx.clone());

        self.state = State::Running {
            writer_handle,
            done_tx,
            recycle_rx,
        };
    }

    fn pause(&mut self) -> io::Result<()> {
        if matches!(self.state, State::Paused(_)) {
            return Ok(());
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Running {
            writer_handle,
            done_tx,
            recycle_rx,
        } = state
        else {
            unreachable!();
        };

        drop(done_tx);
        drop(recycle_rx);

        let (inner, result) = writer_handle.join().unwrap();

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
            done_tx,
            recycle_rx,
            ..
        } = &mut self.state
        else {
            unreachable!();
        };

        let Ok(mut next_buffer) = recycle_rx.recv() else {
            return self.pause();
        };

        next_buffer.src.clear();

        let id = self.next_id;
        self.next_id += 1;

        let buffer = mem::replace(&mut self.buffer, next_buffer);

        self.pool.submit(Job::Deflate {
            id,
            buffer,
            compression_level: self.compression_level,
            done_tx: done_tx.clone(),
        });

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
    block_size_tx: Option<BlockSizeTx>,
) -> JoinHandle<(W, io::Result<()>)>
where
    W: Write + Send + 'static,
{
    thread::spawn(move || {
        let result = write_frames(&mut writer, reorder_rx, recycle_tx, block_size_tx);
        (writer, result)
    })
}

fn write_frames<W>(
    writer: &mut W,
    mut reorder_rx: ReorderReceiver<Buffer>,
    recycle_tx: RecycleTx,
    mut block_size_tx: Option<BlockSizeTx>,
) -> io::Result<()>
where
    W: Write,
{
    use super::writer::write_frame;

    while let Some(buffer) = reorder_rx.recv()? {
        let block_size = write_frame(writer, &buffer.dst, buffer.crc32, buffer.src.len())?;

        if let Some(tx) = block_size_tx.as_ref()
            && tx.send(block_size).is_err()
        {
            block_size_tx = None;
        }

        let _ = recycle_tx.send(buffer);
    }

    Ok(())
}

pub(super) fn deflate(encoder: &mut Encoder, mut buffer: Buffer) -> io::Result<Buffer> {
    buffer.crc32 = encoder.encode(&buffer.src, &mut buffer.dst)?;
    Ok(buffer)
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

    #[test]
    fn test_write_with_a_shared_thread_pool_and_different_compression_levels() -> io::Result<()> {
        use crate::io::{ThreadPool, multithreaded_writer::Builder, writer::CompressionLevel};

        fn write(pool: ThreadPool, level: u8, data: &[u8]) -> io::Result<Vec<u8>> {
            let compression_level = CompressionLevel::new(level)
                .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidInput))?;

            let mut writer = Builder::default()
                .set_thread_pool(pool)
                .set_compression_level(compression_level)
                .build_from_writer(Vec::new());

            writer.write_all(data)?;
            writer.finish()
        }

        let data: Vec<u8> = (0..1 << 16)
            .flat_map(|i: u32| format!("{}\t{}\n", i % 997, i % 7).into_bytes())
            .collect();

        let worker_count = const { NonZero::new(1).unwrap() };

        let expected = write(ThreadPool::new(worker_count), 9, &data)?;

        let pool = ThreadPool::new(worker_count);
        write(pool.clone(), 1, &data)?;
        let actual = write(pool, 9, &data)?;

        assert_eq!(actual, expected);

        Ok(())
    }
}
