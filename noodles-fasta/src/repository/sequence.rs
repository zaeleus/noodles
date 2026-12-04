use std::{
    ops::{Index, Range},
    sync::Arc,
};

use noodles_core::{position::SequenceIndex, region::Interval};

/// A shared, immutable repository sequence.
#[derive(Clone, Debug, Default)]
pub struct Sequence {
    buf: Arc<[u8]>,
    range: Range<usize>,
}

impl Sequence {
    /// Returns a subsequence of the given interval.
    pub fn slice<I>(&self, interval: I) -> Option<Self>
    where
        I: Into<Interval>,
    {
        let interval = interval.into();
        let len = self.range.len();

        // 0-based [start, end)
        let start = interval
            .start()
            .map(|position| usize::from(position) - 1)
            .unwrap_or(0)
            .min(len);

        let end = interval.end().map(usize::from).unwrap_or(len).min(len);

        if start <= end {
            let offset = self.range.start;

            Some(Self {
                buf: Arc::clone(&self.buf),
                range: (start + offset)..(end + offset),
            })
        } else {
            None
        }
    }
}

impl AsRef<[u8]> for Sequence {
    fn as_ref(&self) -> &[u8] {
        &self.buf[self.range.clone()]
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
