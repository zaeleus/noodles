use std::io;

use noodles_core::region::Interval;

use super::{Sequence, resolve_interval};

/// A repository adapter.
pub trait Adapter: Send + Sync {
    /// Returns the record with the given name.
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>>;

    /// Returns the subsequence with the given name and interval.
    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        let range = resolve_interval(interval)?;

        Ok(self
            .get(name)?
            .map(|sequence| sequence.into_slice_range(range)))
    }
}
