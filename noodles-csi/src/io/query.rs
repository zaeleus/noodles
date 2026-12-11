use std::{
    io::{self, BufRead, Read},
    vec,
};

use noodles_bgzf as bgzf;

use super::IndexedRecords;
use crate::binning_index::index::{Header, reference_sequence::bin::Chunk};

enum State {
    Seek,
    Read(bgzf::VirtualPosition),
    Done,
}

/// A query reader.
///
/// This reader returns the uncompressed data between all the given chunks.
pub struct Query<'r, R> {
    reader: &'r mut R,
    chunks: vec::IntoIter<Chunk>,
    chunks_are_disjoint_and_sorted: bool,
    state: State,
}

impl<'r, R> Query<'r, R> {
    /// Creates a query reader.
    pub fn new(reader: &'r mut R, chunks: Vec<Chunk>) -> Self {
        let chunks_are_disjoint_and_sorted = chunks.windows(2).all(|w| w[0].end() <= w[1].start());

        Self {
            reader,
            chunks: chunks.into_iter(),
            chunks_are_disjoint_and_sorted,
            state: State::Seek,
        }
    }
}

impl<R> Query<'_, R> {
    /// Skips data that cannot match because records start past the query interval.
    ///
    /// The caller has read a record of a coordinate-sorted file that starts past the end of the
    /// query interval. No later record in the current chunk can match. If the chunks are disjoint
    /// and in file order, no later chunk can either, and the query ends; otherwise, reading
    /// continues at the next chunk.
    pub fn skip_past_interval(&mut self) {
        if self.chunks_are_disjoint_and_sorted {
            self.state = State::Done;
        } else if matches!(self.state, State::Read(_)) {
            self.state = State::Seek;
        }
    }
}

impl<R> Query<'_, R>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    /// Creates an iterator that parses indexed records.
    pub fn indexed_records(self, header: &Header) -> IndexedRecords<Self> {
        IndexedRecords::new(self, header)
    }
}

impl<R> Read for Query<'_, R>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut src = self.fill_buf()?;
        let amt = src.read(buf)?;
        self.consume(amt);
        Ok(amt)
    }
}

impl<R> BufRead for Query<'_, R>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        loop {
            match self.state {
                State::Seek => {
                    self.state = match self.chunks.next() {
                        Some(chunk) => {
                            self.reader.seek_to_virtual_position(chunk.start())?;
                            State::Read(chunk.end())
                        }
                        None => State::Done,
                    }
                }
                State::Read(chunk_end) => {
                    if self.reader.virtual_position() < chunk_end {
                        return self.reader.fill_buf();
                    } else {
                        self.state = State::Seek;
                    }
                }
                State::Done => return Ok(&[]),
            }
        }
    }

    fn consume(&mut self, amt: usize) {
        self.reader.consume(amt);
    }
}
