use std::io;

use crate::{
    container::{
        block,
        compression_header::{
            Encoding,
            encoding::{
                Encode,
                codec::{Byte, Integer},
            },
        },
    },
    io::{BitWriter, writer::container::slice::writer::ExternalDataWriters},
};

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

impl<'en> Encode<'en> for ByteArray {
    type Value = &'en [u8];

    fn encode(
        &self,
        core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: Self::Value,
    ) -> io::Result<()> {
        match self {
            Self::ByteArrayLength {
                len_encoding,
                value_encoding,
            } => {
                let len = i32::try_from(value.len())
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
                len_encoding.encode(core_data_writer, external_data_writers, len)?;

                for &v in value {
                    value_encoding.encode(core_data_writer, external_data_writers, v)?;
                }

                Ok(())
            }
            Self::ByteArrayStop {
                stop_byte,
                block_content_id,
            } => {
                let dst = external_data_writers
                    .get_mut(block_content_id)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("missing external block: {block_content_id}"),
                        )
                    })?;

                dst.extend(value);
                dst.push(*stop_byte);

                Ok(())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode() -> io::Result<()> {
        fn t(
            encoding: &Encoding<ByteArray>,
            value: &[u8],
            expected_core_data: &[u8],
            expected_external_data: &[u8],
        ) -> io::Result<()> {
            let mut core_data_writer = BitWriter::default();

            let block_content_id = 1;
            let mut external_data_writers = ExternalDataWriters::new();
            external_data_writers.insert(block_content_id, Vec::new());

            encoding.encode(&mut core_data_writer, &mut external_data_writers, value)?;

            let actual_core_data = core_data_writer.finish()?;
            assert_eq!(actual_core_data, expected_core_data);

            let actual_external_data = external_data_writers.get_mut(&block_content_id).unwrap();
            assert_eq!(actual_external_data, expected_external_data);

            Ok(())
        }

        let block_content_id = 1;
        let len_encoding = Encoding::new(Integer::External { block_content_id });
        let value_encoding = Encoding::new(Byte::External { block_content_id });
        t(
            &Encoding::new(ByteArray::ByteArrayLength {
                len_encoding,
                value_encoding,
            }),
            b"ndls",
            &[],
            &[0x04, b'n', b'd', b'l', b's'],
        )?;

        t(
            &Encoding::new(ByteArray::ByteArrayStop {
                stop_byte: 0x00,
                block_content_id: 1,
            }),
            b"ndls",
            &[],
            &[b'n', b'd', b'l', b's', 0x00],
        )?;

        Ok(())
    }
}
