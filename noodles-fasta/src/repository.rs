//! Sequence repository.

mod adapter;
pub mod adapters;
mod sequence;

use noodles_core::region::Interval;

pub use self::{adapter::Adapter, sequence::Sequence};

use std::{fmt, io, ops::Range, sync::Arc};

/// A sequence repository.
#[derive(Clone)]
pub struct Repository(Arc<dyn Adapter>);

impl Repository {
    /// Creates a sequence repository.
    pub fn new<A>(adapter: A) -> Self
    where
        A: Adapter + 'static,
    {
        Self(Arc::new(adapter))
    }

    /// Looks up the sequence of the given name.
    pub fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        self.0.get(name)
    }

    /// Looks up the subsequence of the given name and interval.
    pub fn get_interval<I>(&self, name: &[u8], interval: I) -> io::Result<Option<Sequence>>
    where
        I: Into<Interval>,
    {
        self.0.get_interval(name, interval.into())
    }
}

impl Default for Repository {
    fn default() -> Self {
        Self::new(adapters::Empty::new())
    }
}

impl fmt::Debug for Repository {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Repository").finish_non_exhaustive()
    }
}

fn resolve_interval(interval: Interval) -> io::Result<Range<usize>> {
    if let (Some(start), Some(end)) = (interval.start(), interval.end())
        && start > end
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid interval",
        ));
    }

    let start = interval
        .start()
        .map(|position| usize::from(position) - 1)
        .unwrap_or(0);

    let end = interval.end().map(usize::from).unwrap_or(usize::MAX);

    Ok(start..end)
}

#[cfg(test)]
mod tests {
    use super::{adapters::Records, *};
    use crate::{Record, record::Definition};

    #[test]
    fn test_get() -> io::Result<()> {
        let sq0 = Record::new(
            Definition::new("sq0", None),
            crate::record::Sequence::from(b"ACGT".to_vec()),
        );
        let repository = Repository::new(Records::from(vec![sq0.clone()]));

        assert_eq!(
            repository.get(b"sq0")?,
            Some(Sequence::from(sq0.sequence().as_ref()))
        );
        assert!(repository.get(b"sq1")?.is_none());

        Ok(())
    }
}
