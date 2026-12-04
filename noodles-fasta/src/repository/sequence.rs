use std::{
    fmt,
    ops::{Index, Range},
    sync::Arc,
};

use bstr::ByteSlice;
use noodles_core::{position::SequenceIndex, region::Interval};

use super::resolve_interval;

/// A shared, immutable repository sequence.
#[derive(Clone, Default)]
pub struct Sequence {
    buf: Arc<[u8]>,
    range: Range<usize>,
}

impl Sequence {
    /// Returns the length of the sequence.
    pub fn len(&self) -> usize {
        self.as_ref().len()
    }

    /// Returns whether there are any bases.
    pub fn is_empty(&self) -> bool {
        self.as_ref().is_empty()
    }

    /// Returns a subsequence of the given interval.
    pub fn slice<I>(&self, interval: I) -> Option<Self>
    where
        I: Into<Interval>,
    {
        let range = resolve_interval(interval.into()).ok()?;
        Some(self.slice_range(range))
    }

    // 0-based [start, end)
    pub(crate) fn slice_range(&self, range: Range<usize>) -> Self {
        let len = self.len();
        let start = range.start.min(len);
        let end = range.end.min(len).max(start);
        let offset = self.range.start;

        Self {
            buf: Arc::clone(&self.buf),
            range: (start + offset)..(end + offset),
        }
    }
}

impl AsRef<[u8]> for Sequence {
    fn as_ref(&self) -> &[u8] {
        &self.buf[self.range.clone()]
    }
}

impl fmt::Debug for Sequence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Sequence")
            .field(&self.as_ref().as_bstr())
            .finish()
    }
}

impl Eq for Sequence {}

impl From<&[u8]> for Sequence {
    fn from(buf: &[u8]) -> Self {
        let range = 0..buf.len();

        Self {
            buf: Arc::from(buf),
            range,
        }
    }
}

impl From<Vec<u8>> for Sequence {
    fn from(buf: Vec<u8>) -> Self {
        let range = 0..buf.len();

        Self {
            buf: Arc::from(buf),
            range,
        }
    }
}

impl<I> Index<I> for Sequence
where
    I: SequenceIndex<u8>,
{
    type Output = I::Output;

    fn index(&self, index: I) -> &Self::Output {
        index.index(self.as_ref())
    }
}

impl PartialEq for Sequence {
    fn eq(&self, other: &Self) -> bool {
        self.as_ref() == other.as_ref()
    }
}

#[cfg(test)]
mod tests {
    use noodles_core::Position;

    use super::*;

    #[test]
    fn test_slice() {
        let sequence = Sequence::from(&b"ACGT"[..]);

        assert_eq!(sequence.slice(..), Some(Sequence::from(&b"ACGT"[..])));

        let start = const { Position::new(2).unwrap() };
        let end = const { Position::new(3).unwrap() };
        assert_eq!(
            sequence.slice(start..=end),
            Some(Sequence::from(&b"CG"[..]))
        );
        assert_eq!(sequence.slice(..=end), Some(Sequence::from(&b"ACG"[..])));
        assert_eq!(sequence.slice(start..), Some(Sequence::from(&b"CGT"[..])));

        let position = const { Position::new(8).unwrap() };
        assert_eq!(
            sequence.slice(..=position),
            Some(Sequence::from(&b"ACGT"[..]))
        );
        assert_eq!(sequence.slice(position..), Some(Sequence::default()));
        assert_eq!(sequence.slice(Position::MAX..), Some(Sequence::default()));

        assert!(sequence.slice(end..=start).is_none());
    }
}
