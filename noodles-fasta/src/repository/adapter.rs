use std::io;

use super::Sequence;

/// A repository adapter.
pub trait Adapter: Send + Sync {
    /// Returns the record with the given name.
    fn get(&mut self, name: &[u8]) -> io::Result<Option<Sequence>>;
}
