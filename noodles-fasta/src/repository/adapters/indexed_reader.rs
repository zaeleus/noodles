use std::{
    io::{self, BufRead, Seek},
    sync::Mutex,
};

use noodles_core::{Region, region::Interval};

use crate::repository::{Adapter, Sequence};

/// An indexed reader adapter.
pub struct IndexedReader<R> {
    reader: Mutex<crate::io::IndexedReader<R>>,
}

impl<R> IndexedReader<R>
where
    R: BufRead + Seek,
{
    /// Creates an indexed reader adapter.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_fasta::{self as fasta, fai, repository::adapters::IndexedReader};
    /// let index = fai::Index::default();
    /// let reader = fasta::io::IndexedReader::new(io::empty(), index);
    /// let adapter = IndexedReader::new(reader);
    /// ```
    pub fn new(reader: crate::io::IndexedReader<R>) -> Self {
        Self {
            reader: Mutex::new(reader),
        }
    }
}

impl<R> Adapter for IndexedReader<R>
where
    R: BufRead + Seek + Send,
{
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        self.get_interval(name, Interval::from(..))
    }

    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        let mut reader = self
            .reader
            .lock()
            .map_err(|e| io::Error::other(e.to_string()))?;

        if !reader.index().as_ref().iter().any(|r| r.name() == name) {
            return Ok(None);
        }

        let region = Region::new(name, interval);

        reader
            .query(&region)
            .map(|record| Some(Sequence::from(record.into_sequence().into_inner())))
    }
}
