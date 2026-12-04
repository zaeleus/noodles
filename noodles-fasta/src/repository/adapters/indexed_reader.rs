use std::{
    io::{self, BufRead, Seek},
    sync::Mutex,
};

use noodles_core::{Region, region::Interval};

use crate::repository::{Adapter, Sequence, resolve_interval};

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
        resolve_interval(interval)?;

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

#[cfg(test)]
mod tests {
    use std::{io::Cursor, num::NonZero};

    use noodles_core::Position;

    use super::*;
    use crate::fai;

    #[test]
    fn test_get() -> io::Result<()> {
        let src = b">sq0\nACGT\n";

        let index = fai::Index::from(vec![fai::Record::new(
            "sq0",
            4,
            5,
            const { NonZero::new(4).unwrap() },
            const { NonZero::new(5).unwrap() },
        )]);

        let reader = crate::io::IndexedReader::new(Cursor::new(src), index);
        let adapter = IndexedReader::new(reader);

        assert_eq!(adapter.get(b"sq0")?, Some(Sequence::from(&b"ACGT"[..])));
        assert!(adapter.get(b"sq1")?.is_none());

        Ok(())
    }

    #[test]
    fn test_get_interval() -> io::Result<()> {
        let src = b">sq0\nACGT\n";

        let index = fai::Index::from(vec![fai::Record::new(
            "sq0",
            4,
            5,
            const { NonZero::new(4).unwrap() },
            const { NonZero::new(5).unwrap() },
        )]);

        let reader = crate::io::IndexedReader::new(Cursor::new(src), index);
        let adapter = IndexedReader::new(reader);

        let start = const { Position::new(2).unwrap() };
        let end = const { Position::new(3).unwrap() };
        let interval = (start..=end).into();

        assert_eq!(
            adapter.get_interval(b"sq0", interval)?,
            Some(Sequence::from(&b"CG"[..]))
        );
        assert!(adapter.get_interval(b"sq1", interval)?.is_none());

        assert!(matches!(
            adapter.get_interval(b"sq0", (end..=start).into()),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }
}
