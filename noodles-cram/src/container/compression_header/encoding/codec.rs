mod byte;
mod byte_array;
mod integer;

use std::io;

pub use self::{byte::Byte, byte_array::ByteArray, integer::Integer};
use crate::io::{BitWriter, writer::container::slice::records::ExternalDataWriters};

pub trait Encode<'en> {
    type Value;

    fn encode(
        &self,
        core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: Self::Value,
    ) -> io::Result<()>;
}
