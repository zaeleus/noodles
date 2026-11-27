use std::io;

use super::{Byte, Integer, missing_data_series_encoding, missing_external_block};
use crate::{
    container::{
        block,
        compression_header::{self, Encoding, data_series_encodings::DataSeries},
    },
    io::{BitWriter, writer::container::slice::writer::ExternalDataWriters},
};

#[expect(clippy::enum_variant_names)]
pub(crate) enum ByteArray {
    ByteArrayLength {
        len_codec: Integer,
        value_codec: Byte,
    },
    ByteArrayStop {
        stop_byte: u8,
        writer_index: usize,
    },
    MissingDataSeries(DataSeries),
    MissingExternalBlock(block::ContentId),
}

impl ByteArray {
    pub(crate) fn resolve(
        encoding: Option<&Encoding<compression_header::encoding::codec::ByteArray>>,
        data_series: DataSeries,
        external_data_writers: &ExternalDataWriters,
    ) -> Self {
        match encoding {
            Some(encoding) => Self::from_codec(encoding.get(), external_data_writers),
            None => Self::MissingDataSeries(data_series),
        }
    }

    pub(crate) fn from_codec(
        codec: &compression_header::encoding::codec::ByteArray,
        external_data_writers: &ExternalDataWriters,
    ) -> Self {
        match codec {
            compression_header::encoding::codec::ByteArray::ByteArrayLength {
                len_encoding,
                value_encoding,
            } => Self::ByteArrayLength {
                len_codec: Integer::from_codec(len_encoding.get(), external_data_writers),
                value_codec: Byte::from_codec(value_encoding.get(), external_data_writers),
            },
            compression_header::encoding::codec::ByteArray::ByteArrayStop {
                stop_byte,
                block_content_id,
            } => match external_data_writers.get_index_of(block_content_id) {
                Some(i) => Self::ByteArrayStop {
                    stop_byte: *stop_byte,
                    writer_index: i,
                },
                None => Self::MissingExternalBlock(*block_content_id),
            },
        }
    }

    pub(crate) fn encode(
        &self,
        core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: &[u8],
    ) -> io::Result<()> {
        match self {
            Self::ByteArrayLength {
                len_codec,
                value_codec,
            } => {
                let len = i32::try_from(value.len())
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
                len_codec.encode(core_data_writer, external_data_writers, len)?;

                value_codec.encode_extend(core_data_writer, external_data_writers, value)?;

                Ok(())
            }
            Self::ByteArrayStop {
                stop_byte,
                writer_index,
            } => {
                let dst = external_data_writers.get_index_mut(*writer_index);
                dst.extend(value);
                dst.push(*stop_byte);
                Ok(())
            }
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(*data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(*id)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode() -> io::Result<()> {
        fn t(
            encoding: &Encoding<compression_header::encoding::codec::ByteArray>,
            value: &[u8],
            expected_core_data: &[u8],
            expected_external_data: &[u8],
        ) -> io::Result<()> {
            let mut core_data_writer = BitWriter::default();

            let mut external_data_writers = ExternalDataWriters::new();
            external_data_writers.insert(1, Vec::new());

            let codec = ByteArray::from_codec(encoding.get(), &external_data_writers);
            codec.encode(&mut core_data_writer, &mut external_data_writers, value)?;

            let actual_core_data = core_data_writer.finish()?;
            assert_eq!(actual_core_data, expected_core_data);

            let actual_external_data = external_data_writers.get_index_mut(0);
            assert_eq!(actual_external_data, expected_external_data);

            Ok(())
        }

        let block_content_id = 1;

        let len_encoding = Encoding::new(compression_header::encoding::codec::Integer::External {
            block_content_id,
        });
        let value_encoding =
            Encoding::new(compression_header::encoding::codec::Byte::External { block_content_id });
        t(
            &Encoding::new(
                compression_header::encoding::codec::ByteArray::ByteArrayLength {
                    len_encoding,
                    value_encoding,
                },
            ),
            b"ndls",
            &[],
            &[0x04, b'n', b'd', b'l', b's'],
        )?;

        t(
            &Encoding::new(
                compression_header::encoding::codec::ByteArray::ByteArrayStop {
                    stop_byte: 0x00,
                    block_content_id,
                },
            ),
            b"ndls",
            &[],
            &[b'n', b'd', b'l', b's', 0x00],
        )?;

        let mut core_data_writer = BitWriter::default();
        let mut external_data_writers = ExternalDataWriters::new();

        // missing data series
        let codec = ByteArray::resolve(None, DataSeries::BamFlags, &external_data_writers);
        assert!(matches!(
            codec.encode(&mut core_data_writer, &mut external_data_writers, &[]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(
            compression_header::encoding::codec::ByteArray::ByteArrayStop {
                stop_byte: 0x00,
                block_content_id,
            },
        );
        let codec = ByteArray::resolve(
            Some(&encoding),
            DataSeries::BamFlags,
            &external_data_writers,
        );
        assert!(matches!(
            codec.encode(&mut core_data_writer, &mut external_data_writers, &[]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
