pub mod codec;
mod kind;

pub use self::kind::Kind;

use std::io;

use self::codec::Encode;
use crate::io::{BitWriter, writer::container::slice::records::ExternalDataWriters};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Encoding<C>(C);

impl<C> Encoding<C> {
    pub fn new(codec: C) -> Self {
        Self(codec)
    }

    pub fn get(&self) -> &C {
        &self.0
    }
}

impl<'en, C> Encoding<C>
where
    C: Encode<'en>,
{
    pub fn encode(
        &self,
        core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: C::Value,
    ) -> io::Result<()> {
        self.get()
            .encode(core_data_writer, external_data_writers, value)
    }
}
