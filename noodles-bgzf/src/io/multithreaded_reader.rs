use std::{
    io::{self, BufRead, Read, Seek, SeekFrom},
    mem,
    num::NonZero,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};

use super::{
    Block, ReorderReceiver,
    reader::frame::{MAX_FRAME_SIZE, block_initialize},
};
use crate::{BGZF_HEADER_SIZE, VirtualPosition, deflate::Decoder, gz, gzi};

type InflateTx = Sender<(usize, Batch, DoneTx)>;
type InflateRx = Receiver<(usize, Batch, DoneTx)>;
type DoneTx = Sender<(usize, io::Result<Batch>)>;
type RecycleTx = Sender<Batch>;
type RecycleRx = Receiver<Batch>;

const MIN_FRAME_SIZE: usize = BGZF_HEADER_SIZE + gz::TRAILER_SIZE;
const BATCH_BUF_SIZE: usize = 128 * 1024;

enum State<R> {
    Paused(R),
    Running {
        reader_handle: JoinHandle<R>,
        reorder_rx: ReorderReceiver<Batch>,
        recycle_tx: RecycleTx,
    },
    Done,
}

struct Batch {
    buf: Box<[u8; BATCH_BUF_SIZE]>,
    frames: Vec<(usize, usize)>,
    blocks: Vec<Block>,
    len: usize,
    i: usize,
    err: Option<io::Error>,
}

impl Default for Batch {
    fn default() -> Self {
        Self {
            buf: Box::new([0; BATCH_BUF_SIZE]),
            frames: Vec::new(),
            blocks: Vec::new(),
            len: 0,
            i: 0,
            err: None,
        }
    }
}

/// A multithreaded BGZF reader.
///
/// This is a multithreaded BGZF reader that uses a thread pool to decompress block data. It places
/// the inner reader on its own thread to read raw frames asynchronously.
pub struct MultithreadedReader<R> {
    inflate_tx: Option<InflateTx>,
    inflater_handles: Vec<JoinHandle<()>>,
    state: State<R>,
    position: u64,
    batch: Batch,
    block: Block,
}

impl<R> MultithreadedReader<R> {
    /// Returns the current position of the stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// assert_eq!(reader.position(), 0);
    /// ```
    pub fn position(&self) -> u64 {
        self.position
    }

    /// Returns the current virtual position of the stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// assert_eq!(reader.virtual_position(), bgzf::VirtualPosition::MIN);
    /// ```
    pub fn virtual_position(&self) -> VirtualPosition {
        self.block.virtual_position()
    }

    /// Shuts down the reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// reader.finish()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn finish(mut self) -> io::Result<R> {
        self.shutdown()
    }

    fn shutdown(&mut self) -> io::Result<R> {
        let state = mem::replace(&mut self.state, State::Done);

        let result = match state {
            State::Paused(inner) => Ok(inner),
            State::Running {
                reader_handle,
                reorder_rx,
                recycle_tx,
            } => {
                drop(recycle_tx);

                let drain_err = reorder_rx.drain(|batch| batch.err);
                let err = self.batch.err.take().or(drain_err);

                let inner = reader_handle.join().unwrap();

                if let Some(e) = err { Err(e) } else { Ok(inner) }
            }
            State::Done => panic!("invalid state"),
        };

        self.inflate_tx.take();

        for handle in self.inflater_handles.drain(..) {
            handle.join().unwrap();
        }

        result
    }
}

impl<R> MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    /// Creates a multithreaded BGZF reader with a worker count of 1.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// ```
    pub fn new(inner: R) -> Self {
        Self::with_worker_count(NonZero::<usize>::MIN, inner)
    }

    /// Creates a multithreaded BGZF reader with a worker count.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use std::num::NonZero;
    /// use noodles_bgzf as bgzf;
    /// let reader = bgzf::io::MultithreadedReader::with_worker_count(
    ///     NonZero::<usize>::MIN,
    ///     io::empty(),
    /// );
    /// ```
    pub fn with_worker_count(worker_count: NonZero<usize>, inner: R) -> Self {
        let batch_count = worker_count.get() * 2;
        let (inflate_tx, inflate_rx) = crossbeam_channel::bounded(batch_count);
        let inflater_handles = spawn_inflaters(worker_count, inflate_rx);

        Self {
            inflate_tx: Some(inflate_tx),
            inflater_handles,
            state: State::Paused(inner),
            position: 0,
            batch: Batch::default(),
            block: Block::default(),
        }
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    /// let mut reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        self.pause();

        match &mut self.state {
            State::Paused(inner) => inner,
            _ => panic!("invalid state"),
        }
    }

    fn resume(&mut self) {
        if matches!(self.state, State::Running { .. }) {
            return;
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Paused(inner) = state else {
            panic!("invalid state");
        };

        let worker_count = self.inflater_handles.len();
        let batch_count = worker_count * 2;

        let inflate_tx = self.inflate_tx.as_ref().expect("invalid state").clone();
        let (done_tx, done_rx) = crossbeam_channel::bounded(batch_count);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded(batch_count);

        for _ in 0..batch_count {
            recycle_tx.send(Batch::default()).unwrap();
        }

        let reader_handle = spawn_reader(inner, inflate_tx, done_tx, recycle_rx);

        self.batch.len = 0;
        self.batch.i = 0;
        self.batch.err = None;

        self.state = State::Running {
            reader_handle,
            reorder_rx: ReorderReceiver::new(done_rx, batch_count),
            recycle_tx,
        };
    }

    fn pause(&mut self) {
        if matches!(self.state, State::Paused(_)) {
            return;
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Running {
            reader_handle,
            reorder_rx,
            recycle_tx,
        } = state
        else {
            panic!("invalid state");
        };

        drop(recycle_tx);

        // Discard read errors.
        let _ = reorder_rx.drain(|_| None);

        let inner = reader_handle.join().unwrap();

        self.batch.len = 0;
        self.batch.i = 0;
        self.batch.err = None;

        self.state = State::Paused(inner);
    }

    fn read_block(&mut self) -> io::Result<()> {
        self.resume();

        let State::Running {
            reorder_rx,
            recycle_tx,
            ..
        } = &mut self.state
        else {
            panic!("invalid state");
        };

        loop {
            if self.batch.i < self.batch.len {
                let i = self.batch.i;
                self.batch.i += 1;

                mem::swap(&mut self.block, &mut self.batch.blocks[i]);
                self.block.set_position(self.position);

                self.position += self.block.size();

                if self.block.data().len() > 0 {
                    break;
                }

                continue;
            }

            if let Some(e) = self.batch.err.take() {
                return Err(e);
            }

            if let Some(batch) = reorder_rx.recv()? {
                let prev_batch = mem::replace(&mut self.batch, batch);
                recycle_tx.send(prev_batch).ok();
            } else {
                block_initialize(&mut self.block, 0, 0);
                self.block.set_position(self.position);
                break;
            }
        }

        Ok(())
    }
}

impl<R> Drop for MultithreadedReader<R> {
    fn drop(&mut self) {
        if !matches!(self.state, State::Done) {
            let _ = self.shutdown();
        }
    }
}

impl<R> Read for MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut src = self.fill_buf()?;
        let amt = src.read(buf)?;
        self.consume(amt);
        Ok(amt)
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        use super::reader::default_read_exact;

        if let Some(src) = self.block.data().as_ref().get(..buf.len()) {
            buf.copy_from_slice(src);
            self.consume(src.len());
            Ok(())
        } else {
            default_read_exact(self, buf)
        }
    }
}

impl<R> BufRead for MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if !self.block.data().has_remaining() {
            self.read_block()?;
        }

        Ok(self.block.data().as_ref())
    }

    fn consume(&mut self, amt: usize) {
        self.block.data_mut().consume(amt);
    }
}

impl<R> crate::io::Read for MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    fn virtual_position(&self) -> VirtualPosition {
        self.block.virtual_position()
    }
}

impl<R> crate::io::BufRead for MultithreadedReader<R> where R: Read + Send + 'static {}

impl<R> crate::io::Seek for MultithreadedReader<R>
where
    R: Read + Send + Seek + 'static,
{
    fn seek_to_virtual_position(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        let (cpos, upos) = pos.into();

        self.get_mut().seek(SeekFrom::Start(cpos))?;
        self.position = cpos;

        if let Err(e) = self.read_block() {
            block_initialize(&mut self.block, 0, 0);
            self.block.set_position(cpos);
            return Err(e);
        }

        let data = self.block.data_mut();

        if usize::from(upos) <= data.len() {
            data.set_position(usize::from(upos));
        } else {
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }

        Ok(pos)
    }

    fn seek_with_index(&mut self, index: &gzi::Index, pos: SeekFrom) -> io::Result<u64> {
        let SeekFrom::Start(pos) = pos else {
            unimplemented!();
        };

        let virtual_position = index.query(pos)?;
        self.seek_to_virtual_position(virtual_position)?;
        Ok(pos)
    }
}

fn spawn_reader<R>(
    mut reader: R,
    inflate_tx: InflateTx,
    done_tx: DoneTx,
    recycle_rx: RecycleRx,
) -> JoinHandle<R>
where
    R: Read + Send + 'static,
{
    thread::spawn(move || {
        let mut id = 0;
        let mut rest = Vec::with_capacity(MAX_FRAME_SIZE);
        let mut is_eof = false;

        while let Ok(mut batch) = recycle_rx.recv() {
            match read_batch(&mut reader, &mut rest, &mut is_eof, &mut batch) {
                Ok(true) => {}
                Ok(false) => break,
                Err(e) => {
                    let _ = done_tx.send((id, Err(e)));
                    break;
                }
            }

            let has_err = batch.err.is_some();

            if inflate_tx.send((id, batch, done_tx.clone())).is_err() || has_err {
                break;
            }

            id += 1;
        }

        reader
    })
}

fn read_batch<R>(
    reader: &mut R,
    rest: &mut Vec<u8>,
    is_eof: &mut bool,
    batch: &mut Batch,
) -> io::Result<bool>
where
    R: Read,
{
    batch.frames.clear();
    batch.err = None;

    let mut buf_len = rest.len();

    if buf_len > 0 {
        batch.buf[..buf_len].copy_from_slice(rest);
        rest.clear();
    }

    let mut pos = 0;

    while !*is_eof && buf_len < BATCH_BUF_SIZE {
        match reader.read(&mut batch.buf[buf_len..]) {
            Ok(0) => *is_eof = true,
            Ok(n) => buf_len += n,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => {
                batch.err = Some(e);
                break;
            }
        }
    }

    while buf_len - pos >= BGZF_HEADER_SIZE {
        let header_buf = &batch.buf[pos..pos + BGZF_HEADER_SIZE];

        let bsize = header_buf
            .last_chunk()
            .map(|buf| u16::from_le_bytes(*buf))
            .unwrap();

        let block_size = usize::from(bsize) + 1;

        if block_size < MIN_FRAME_SIZE {
            let err = io::Error::new(io::ErrorKind::InvalidData, "invalid frame size");

            if batch.frames.is_empty() {
                return Err(err);
            }

            batch.err = Some(err);

            break;
        }

        if pos + block_size > buf_len {
            break;
        }

        batch.frames.push((pos, pos + block_size));

        pos += block_size;
    }

    let remainder = &batch.buf[pos..buf_len];

    if batch.frames.is_empty() {
        if let Some(e) = batch.err.take() {
            return Err(e);
        }

        if remainder.len() >= BGZF_HEADER_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "failed to fill whole buffer",
            ));
        }

        return Ok(false);
    }

    if batch.err.is_none() {
        rest.extend(remainder);
    }

    Ok(true)
}

fn spawn_inflaters(worker_count: NonZero<usize>, inflate_rx: InflateRx) -> Vec<JoinHandle<()>> {
    use super::reader::frame::parse_block;

    (0..worker_count.get())
        .map(|_| {
            let inflate_rx = inflate_rx.clone();
            let inflate_rx = inflate_rx.clone();

            thread::spawn(move || {
                let mut decoder = Decoder::new();

                while let Ok((id, mut batch, done_tx)) = inflate_rx.recv() {
                    let frame_count = batch.frames.len();

                    if batch.blocks.len() < frame_count {
                        batch.blocks.resize_with(frame_count, Block::default);
                    }

                    let mut len = 0;

                    for (i, &(start, end)) in batch.frames.iter().enumerate() {
                        match parse_block(
                            &mut decoder,
                            &batch.buf[start..end],
                            &mut batch.blocks[i],
                        ) {
                            Ok(()) => len += 1,
                            Err(e) => {
                                batch.err = Some(e);
                                break;
                            }
                        }
                    }

                    let result = if len == 0
                        && let Some(e) = batch.err.take()
                    {
                        Err(e)
                    } else {
                        batch.len = len;
                        batch.i = 0;
                        Ok(batch)
                    };

                    if done_tx.send((id, result)).is_err() {
                        break;
                    }
                }
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::io::Seek;

    #[test]
    fn test_fill_buf_with_frame_reader_error() {
        static DATA: &[u8] = &[
            // EOF block with invalid BSIZE (255)
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0xff, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut reader = MultithreadedReader::new(Cursor::new(DATA));

        assert!(matches!(
            reader.fill_buf(),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }

    #[test]
    fn test_seek_to_virtual_position_with_uncompressed_position_gt_data_len()
    -> Result<(), crate::virtual_position::TryFromU64U16TupleError> {
        #[rustfmt::skip]
        static DATA: &[u8] = &[
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut reader = MultithreadedReader::new(Cursor::new(DATA));

        assert!(matches!(
            reader.seek_to_virtual_position(VirtualPosition::try_from((0, 8))?),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_seek_to_virtual_position() -> Result<(), Box<dyn std::error::Error>> {
        use crate::io::Seek;

        #[rustfmt::skip]
        static DATA: &[u8] = &[
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        const EOF_VIRTUAL_POSITION: VirtualPosition = VirtualPosition::new(63, 0).unwrap();

        let mut reader = MultithreadedReader::new(Cursor::new(DATA));

        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;

        assert_eq!(reader.virtual_position(), EOF_VIRTUAL_POSITION);

        reader.seek_to_virtual_position(const { VirtualPosition::new(0, 3).unwrap() })?;

        buf.clear();
        reader.read_to_end(&mut buf)?;

        assert_eq!(buf, b"dles");
        assert_eq!(reader.virtual_position(), EOF_VIRTUAL_POSITION);

        Ok(())
    }
}
