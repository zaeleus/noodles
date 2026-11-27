use std::io;

use noodles_bam::record::codec::encoder::data::field::write_value;
use noodles_sam::alignment::record_buf::data::field::Value;

use crate::{
    container::compression_header::{Encoding, encoding::codec::ByteArray},
    io::{BitWriter, writer::num::write_itf8},
};

use super::{ExternalDataWriters, codec};

pub(super) enum Field {
    ByteArrayConstantLength {
        len: i32,
        value_writer_index: usize,
    },
    ByteArrayLength {
        len_writer_index: usize,
        value_writer_index: usize,
    },
    ByteArrayStop {
        stop_byte: u8,
        writer_index: usize,
    },
    Generic(codec::ByteArray),
}

impl Field {
    pub(super) fn resolve(
        encoding: &Encoding<ByteArray>,
        external_data_writers: &ExternalDataWriters,
    ) -> Self {
        match codec::ByteArray::from_codec(encoding.get(), external_data_writers) {
            codec::ByteArray::ByteArrayLength {
                len_codec: codec::Integer::Constant(len),
                value_codec: codec::Byte::External(value_writer_index),
            } => Self::ByteArrayConstantLength {
                len,
                value_writer_index,
            },
            codec::ByteArray::ByteArrayLength {
                len_codec: codec::Integer::External(len_writer_index),
                value_codec: codec::Byte::External(value_writer_index),
            } => Self::ByteArrayLength {
                len_writer_index,
                value_writer_index,
            },
            codec::ByteArray::ByteArrayStop {
                stop_byte,
                writer_index,
            } => Self::ByteArrayStop {
                stop_byte,
                writer_index,
            },
            encoding => Self::Generic(encoding),
        }
    }

    pub(super) fn encode(
        &self,
        core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: &Value,
    ) -> io::Result<()> {
        match self {
            Self::ByteArrayConstantLength {
                len,
                value_writer_index,
            } => {
                let actual_len = encoded_value_len(value)?;

                if actual_len != *len {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid constant value length: expected {len}, got {actual_len}"),
                    ));
                }

                let dst = external_data_writers.get_index_mut(*value_writer_index);
                write_value(dst, &value.into())?;

                Ok(())
            }
            Self::ByteArrayLength {
                len_writer_index,
                value_writer_index,
            } => {
                let len_dst = external_data_writers.get_index_mut(*len_writer_index);
                let len = encoded_value_len(value)?;
                write_itf8(len_dst, len)?;

                let value_dst = external_data_writers.get_index_mut(*value_writer_index);
                write_value(value_dst, &value.into())?;

                Ok(())
            }
            Self::ByteArrayStop {
                stop_byte,
                writer_index,
            } => {
                let dst = external_data_writers.get_index_mut(*writer_index);
                write_value(dst, &value.into())?;
                dst.push(*stop_byte);
                Ok(())
            }
            Self::Generic(encoding) => {
                let mut buf = Vec::new();
                write_value(&mut buf, &value.into())?;
                encoding.encode(core_data_writer, external_data_writers, &buf)?;
                Ok(())
            }
        }
    }
}

fn encoded_value_len(value: &Value) -> io::Result<i32> {
    use noodles_sam::alignment::record_buf::data::field::value::Array;

    let len = match value {
        Value::Character(_) | Value::Int8(_) | Value::UInt8(_) => 1,
        Value::Int16(_) | Value::UInt16(_) => 2,
        Value::Int32(_) | Value::UInt32(_) | Value::Float(_) => 4,
        Value::String(s) | Value::Hex(s) => s
            .len()
            .checked_add(1)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid value length"))?,
        Value::Array(array) => {
            const HEADER_SIZE: usize = size_of::<u8>() + size_of::<u32>();

            let len = match array {
                Array::Int8(vs) => Some(vs.len()),
                Array::UInt8(vs) => Some(vs.len()),
                Array::Int16(vs) => vs.len().checked_mul(size_of::<i16>()),
                Array::UInt16(vs) => vs.len().checked_mul(size_of::<u16>()),
                Array::Int32(vs) => vs.len().checked_mul(size_of::<i32>()),
                Array::UInt32(vs) => vs.len().checked_mul(size_of::<u32>()),
                Array::Float(vs) => vs.len().checked_mul(size_of::<f32>()),
            };

            len.and_then(|n| n.checked_add(HEADER_SIZE))
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid value length")
                })?
        }
    };

    i32::try_from(len).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))
}

#[cfg(test)]
mod tests {
    use noodles_sam::alignment::record_buf::data::field::value::Array;

    use super::*;
    use crate::container::compression_header::encoding::codec::{Byte, Integer};

    #[test]
    fn test_encode() -> io::Result<()> {
        fn t(encoding: &Encoding<ByteArray>, value: &Value, expected: &[u8]) -> io::Result<()> {
            let mut core_data_writer = BitWriter::default();

            let mut external_data_writers = ExternalDataWriters::new();
            external_data_writers.insert(1, Vec::new());

            let field = Field::resolve(encoding, &external_data_writers);
            field.encode(&mut core_data_writer, &mut external_data_writers, value)?;

            let core_data_dst = core_data_writer.finish()?;
            assert!(core_data_dst.is_empty());

            let external_data_dst = external_data_writers.get_index_mut(0);
            assert_eq!(external_data_dst, expected);

            Ok(())
        }

        let block_content_id = 1;

        let encoding = Encoding::new(ByteArray::ByteArrayLength {
            len_encoding: Encoding::new(Integer::Huffman {
                alphabet: vec![0x01],
                bit_lens: vec![0],
            }),
            value_encoding: Encoding::new(Byte::External { block_content_id }),
        });

        t(&encoding, &Value::Character(b'n'), b"n")?;

        let encoding = Encoding::new(ByteArray::ByteArrayLength {
            len_encoding: Encoding::new(Integer::External { block_content_id }),
            value_encoding: Encoding::new(Byte::External { block_content_id }),
        });

        t(&encoding, &Value::Character(b'n'), &[0x01, b'n'])?;
        t(&encoding, &Value::Int8(0), &[0x01, 0x00])?;
        t(&encoding, &Value::UInt8(0), &[0x01, 0x00])?;
        t(&encoding, &Value::Int16(0), &[0x02, 0x00, 0x00])?;
        t(&encoding, &Value::UInt16(0), &[0x02, 0x00, 0x00])?;
        t(&encoding, &Value::Int32(0), &[0x04, 0x00, 0x00, 0x00, 0x00])?;
        t(
            &encoding,
            &Value::UInt32(0),
            &[0x04, 0x00, 0x00, 0x00, 0x00],
        )?;
        t(
            &encoding,
            &Value::Float(0.0),
            &[0x04, 0x00, 0x00, 0x00, 0x00],
        )?;
        t(
            &encoding,
            &Value::from("ndls"),
            &[0x05, b'n', b'd', b'l', b's', 0x00],
        )?;
        t(
            &encoding,
            &Value::Hex(b"CAFE".into()),
            &[0x05, b'C', b'A', b'F', b'E', 0x00],
        )?;
        t(
            &encoding,
            &Value::Array(Array::UInt8(vec![8, 13])),
            &[0x07, b'C', 0x02, 0x00, 0x00, 0x00, 0x08, 0x0d],
        )?;

        let encoding = Encoding::new(ByteArray::ByteArrayStop {
            stop_byte: 0x00,
            block_content_id,
        });

        t(&encoding, &Value::Character(b'n'), &[b'n', 0x00])?;

        // length mismatch
        let encoding = Encoding::new(ByteArray::ByteArrayLength {
            len_encoding: Encoding::new(Integer::Huffman {
                alphabet: vec![0x01],
                bit_lens: vec![0],
            }),
            value_encoding: Encoding::new(Byte::External { block_content_id }),
        });
        assert!(matches!(
            t(&encoding, &Value::Int32(0), &[]),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }
}
