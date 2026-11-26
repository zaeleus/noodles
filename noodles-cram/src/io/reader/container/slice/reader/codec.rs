mod byte;
mod byte_array;
mod huffman;
mod integer;

use std::io;

pub(super) use self::{byte::Byte, byte_array::ByteArray, integer::Integer};
use super::ReadRecordError;
use crate::container::{block, compression_header::data_series_encodings::DataSeries};

fn missing_data_series_encoding(data_series: DataSeries) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        ReadRecordError::MissingDataSeriesEncoding(data_series),
    )
}

fn missing_external_block(block_content_id: block::ContentId) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("missing external block: {block_content_id}"),
    )
}

fn unexpected_eof() -> io::Error {
    io::Error::from(io::ErrorKind::UnexpectedEof)
}
