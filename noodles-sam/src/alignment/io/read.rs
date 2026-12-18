use std::io;

use crate::{Header, alignment::Record};

/// An alignment reader.
pub trait Read<R> {
    /// An alignment record.
    type Record: Record;

    /// Reads a SAM header.
    fn read_alignment_header(&mut self) -> io::Result<Header>;

    /// Returns an iterator over records.
    fn alignment_records<'a>(
        &'a mut self,
        header: &'a Header,
    ) -> impl Iterator<Item = io::Result<Self::Record>> + 'a;
}
