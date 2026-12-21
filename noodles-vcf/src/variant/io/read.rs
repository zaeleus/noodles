use std::io;

use crate::{Header, variant::Record};

/// A variant format reader.
pub trait Read<R> {
    /// A variant record.
    type Record: Record;

    /// Reads a VCF header.
    fn read_variant_header(&mut self) -> io::Result<Header>;

    /// Returns an iterator over records.
    fn variant_records<'r, 'h: 'r>(
        &'r mut self,
        header: &'h Header,
    ) -> impl Iterator<Item = io::Result<Self::Record>> + 'r;
}
