use std::{ops::Index, sync::Arc};

use noodles_core::position::SequenceIndex;

/// A shared, immutable repository sequence.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Sequence(Arc<[u8]>);

impl From<&[u8]> for Sequence {
    fn from(buf: &[u8]) -> Self {
        Self(Arc::from(buf))
    }
}

impl AsRef<[u8]> for Sequence {
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

impl From<Vec<u8>> for Sequence {
    fn from(buf: Vec<u8>) -> Self {
        Self(Arc::from(buf))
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
