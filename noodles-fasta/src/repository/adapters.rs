//! Sequence repository adapters.

mod cache;
mod empty;
mod indexed_reader;
mod records;

pub use self::{cache::Cache, empty::Empty, indexed_reader::IndexedReader, records::Records};
