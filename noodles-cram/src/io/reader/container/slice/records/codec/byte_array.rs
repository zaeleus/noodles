use std::{borrow::Cow, io};

use bstr::ByteSlice;

use super::{Byte, Integer, missing_data_series_encoding, missing_external_block, unexpected_eof};
use crate::{
    container::{
        block,
        compression_header::{self, Encoding, data_series_encodings::DataSeries},
    },
    io::{BitReader, reader::container::slice::records::ExternalDataReaders},
};

#[derive(Clone, Copy)]
#[expect(clippy::enum_variant_names)]
pub(crate) enum ByteArray<'ch> {
    ByteArrayLength {
        len_codec: Integer<'ch>,
        value_codec: Byte<'ch>,
    },
    ByteArrayStop {
        stop_byte: u8,
        reader_index: usize,
    },
    MissingDataSeries(DataSeries),
    MissingExternalBlock(block::ContentId),
}

impl<'ch> ByteArray<'ch> {
    pub(crate) fn resolve(
        encoding: Option<&'ch Encoding<compression_header::encoding::codec::ByteArray>>,
        data_series: DataSeries,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match encoding {
            Some(encoding) => Self::from_codec(encoding.get(), external_data_readers),
            None => Self::MissingDataSeries(data_series),
        }
    }

    pub(crate) fn from_codec(
        codec: &'ch compression_header::encoding::codec::ByteArray,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match codec {
            compression_header::encoding::codec::ByteArray::ByteArrayLength {
                len_encoding,
                value_encoding,
            } => Self::ByteArrayLength {
                len_codec: Integer::from_codec(len_encoding.get(), external_data_readers),
                value_codec: Byte::from_codec(value_encoding.get(), external_data_readers),
            },
            compression_header::encoding::codec::ByteArray::ByteArrayStop {
                stop_byte,
                block_content_id,
            } => match external_data_readers.get_index_of(block_content_id) {
                Some(i) => Self::ByteArrayStop {
                    stop_byte: *stop_byte,
                    reader_index: i,
                },
                None => Self::MissingExternalBlock(*block_content_id),
            },
        }
    }

    pub(crate) fn decode<'de>(
        self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<Cow<'de, [u8]>> {
        match self {
            Self::ByteArrayLength {
                len_codec,
                value_codec,
            } => {
                let len = len_codec
                    .decode(core_data_reader, external_data_readers)
                    .and_then(|n| {
                        usize::try_from(n)
                            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
                    })?;

                value_codec.decode_take(core_data_reader, external_data_readers, len)
            }
            Self::ByteArrayStop {
                stop_byte,
                reader_index,
            } => {
                let src = external_data_readers.get_index_mut(reader_index);

                let i = src
                    .as_bstr()
                    .find_byte(stop_byte)
                    .ok_or_else(unexpected_eof)?;

                let (buf, rest) = src.split_at(i);
                *src = &rest[1..];

                Ok(Cow::from(buf))
            }
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(id)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        fn t(
            external_data: &[u8],
            encoding: &Encoding<compression_header::encoding::codec::ByteArray>,
            expected: &[u8],
        ) -> io::Result<()> {
            let mut core_data_reader = BitReader::new(&[]);

            let mut external_data_readers = ExternalDataReaders::new();
            external_data_readers.insert(1, external_data);

            let codec = ByteArray::from_codec(encoding.get(), &external_data_readers);
            let actual = codec.decode(&mut core_data_reader, &mut external_data_readers)?;

            assert_eq!(actual, expected);

            Ok(())
        }

        let block_content_id = 1;
        let len_encoding = Encoding::new(compression_header::encoding::codec::Integer::External {
            block_content_id,
        });
        let value_encoding =
            Encoding::new(compression_header::encoding::codec::Byte::External { block_content_id });

        t(
            &[0x04, 0x6e, 0x64, 0x6c, 0x73],
            &Encoding::new(
                compression_header::encoding::codec::ByteArray::ByteArrayLength {
                    len_encoding,
                    value_encoding,
                },
            ),
            b"ndls",
        )?;
        t(
            &[0x6e, 0x64, 0x6c, 0x73, 0x00],
            &Encoding::new(
                compression_header::encoding::codec::ByteArray::ByteArrayStop {
                    stop_byte: 0x00,
                    block_content_id,
                },
            ),
            b"ndls",
        )?;

        assert!(matches!(
            t(
                &[0x6e, 0x64, 0x6c, 0x73],
                &Encoding::new(
                    compression_header::encoding::codec::ByteArray::ByteArrayStop {
                        stop_byte: 0x00,
                        block_content_id,
                    },
                ),
                b"",
            ),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        let mut core_data_reader = BitReader::new(&[]);
        let mut external_data_readers = ExternalDataReaders::new();

        // missing data series
        let codec = ByteArray::resolve(None, DataSeries::BamFlags, &external_data_readers);
        assert!(matches!(
            codec.decode(&mut core_data_reader, &mut external_data_readers),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(
            compression_header::encoding::codec::ByteArray::ByteArrayStop {
                stop_byte: 0x00,
                block_content_id: 1,
            },
        );
        let codec = ByteArray::resolve(
            Some(&encoding),
            DataSeries::BamFlags,
            &external_data_readers,
        );
        assert!(matches!(
            codec.decode(&mut core_data_reader, &mut external_data_readers),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
