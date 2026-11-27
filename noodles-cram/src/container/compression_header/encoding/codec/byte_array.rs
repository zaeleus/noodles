use super::{Byte, Integer};
use crate::container::{block, compression_header::Encoding};

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ByteArray {
    ByteArrayLength {
        len_encoding: Encoding<Integer>,
        value_encoding: Encoding<Byte>,
    },
    ByteArrayStop {
        stop_byte: u8,
        block_content_id: block::ContentId,
    },
}
