use std::io;

use super::{missing_data_series_encoding, missing_external_block};
use crate::{
    container::{
        block,
        compression_header::{self, Encoding, data_series_encodings::DataSeries},
    },
    io::{BitWriter, writer::container::slice::writer::ExternalDataWriters},
};

pub(crate) enum Byte {
    External(usize),
    Constant(u8),
    Unsupported(Box<compression_header::encoding::codec::Byte>),
    MissingDataSeries(DataSeries),
    MissingExternalBlock(block::ContentId),
}

impl Byte {
    pub(crate) fn resolve(
        encoding: Option<&Encoding<compression_header::encoding::codec::Byte>>,
        data_series: DataSeries,
        external_data_writers: &ExternalDataWriters,
    ) -> Self {
        match encoding {
            Some(encoding) => Self::from_codec(encoding.get(), external_data_writers),
            None => Self::MissingDataSeries(data_series),
        }
    }

    pub(super) fn from_codec(
        codec: &compression_header::encoding::codec::Byte,
        external_data_writers: &ExternalDataWriters,
    ) -> Self {
        match codec {
            compression_header::encoding::codec::Byte::External { block_content_id } => {
                match external_data_writers.get_index_of(block_content_id) {
                    Some(i) => Self::External(i),
                    None => Self::MissingExternalBlock(*block_content_id),
                }
            }
            compression_header::encoding::codec::Byte::Huffman { alphabet, bit_lens } => {
                match (alphabet.as_slice(), bit_lens.as_slice()) {
                    ([n], [0]) => match u8::try_from(*n) {
                        Ok(b) => Self::Constant(b),
                        Err(_) => Self::Unsupported(Box::new(codec.clone())),
                    },
                    _ => Self::Unsupported(Box::new(codec.clone())),
                }
            }
        }
    }

    pub(crate) fn encode(
        &self,
        _core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: u8,
    ) -> io::Result<()> {
        match self {
            Self::External(i) => {
                let dst = external_data_writers.get_index_mut(*i);
                dst.push(value);
                Ok(())
            }
            Self::Constant(expected) => {
                if value == *expected {
                    Ok(())
                } else {
                    Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid constant value: expected {expected}, got {value}"),
                    ))
                }
            }
            Self::Unsupported(codec) => todo!("Byte::encode: {codec:?}"),
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(*data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(*id)),
        }
    }

    pub(crate) fn encode_extend(
        &self,
        _core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        src: &[u8],
    ) -> io::Result<()> {
        match self {
            Self::External(i) => {
                let dst = external_data_writers.get_index_mut(*i);
                dst.extend(src);
                Ok(())
            }
            Self::Constant(expected) => {
                if src.iter().all(|&b| b == *expected) {
                    Ok(())
                } else {
                    Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid constant value: expected {expected}"),
                    ))
                }
            }
            Self::Unsupported(codec) => todo!("Byte::encode_extend: {codec:?}"),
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
            encoding: &Encoding<compression_header::encoding::codec::Byte>,
            value: u8,
            expected_core_data: &[u8],
            expected_external_data: &[u8],
        ) -> io::Result<()> {
            let mut core_data_writer = BitWriter::default();

            let mut external_data_writers = ExternalDataWriters::new();
            external_data_writers.insert(1, Vec::new());

            let codec = Byte::from_codec(encoding.get(), &external_data_writers);
            codec.encode(&mut core_data_writer, &mut external_data_writers, value)?;

            let actual_core_data = core_data_writer.finish()?;
            assert_eq!(actual_core_data, expected_core_data);

            let actual_external_data = external_data_writers.get_index_mut(0);
            assert_eq!(actual_external_data, expected_external_data);

            Ok(())
        }

        t(
            &Encoding::new(compression_header::encoding::codec::Byte::External {
                block_content_id: 1,
            }),
            13,
            &[],
            &[0x0d],
        )?;
        t(
            &Encoding::new(compression_header::encoding::codec::Byte::Huffman {
                alphabet: vec![0x4e],
                bit_lens: vec![0],
            }),
            0x4e,
            &[],
            &[],
        )?;

        let mut core_data_writer = BitWriter::default();
        let mut external_data_writers = ExternalDataWriters::new();

        // constant mismatch
        let encoding = Encoding::new(compression_header::encoding::codec::Byte::Huffman {
            alphabet: vec![0x4e],
            bit_lens: vec![0],
        });
        let codec = Byte::from_codec(encoding.get(), &external_data_writers);
        assert!(matches!(
            codec.encode(&mut core_data_writer, &mut external_data_writers, 0),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        // missing data series
        let codec = Byte::resolve(None, DataSeries::BamFlags, &external_data_writers);
        assert!(matches!(
            codec.encode(&mut core_data_writer, &mut external_data_writers, 0),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(compression_header::encoding::codec::Byte::External {
            block_content_id: 1,
        });
        let codec = Byte::resolve(
            Some(&encoding),
            DataSeries::BamFlags,
            &external_data_writers,
        );
        assert!(matches!(
            codec.encode(&mut core_data_writer, &mut external_data_writers, 0),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_encode_extend() -> io::Result<()> {
        fn t(
            encoding: &Encoding<compression_header::encoding::codec::Byte>,
            src: &[u8],
            expected_core_data: &[u8],
            expected_external_data: &[u8],
        ) -> io::Result<()> {
            let mut core_data_writer = BitWriter::default();

            let mut external_data_writers = ExternalDataWriters::new();
            external_data_writers.insert(1, Vec::new());

            let codec = Byte::from_codec(encoding.get(), &external_data_writers);
            codec.encode_extend(&mut core_data_writer, &mut external_data_writers, src)?;

            let actual_core_data = core_data_writer.finish()?;
            assert_eq!(actual_core_data, expected_core_data);

            let actual_external_data = external_data_writers.get_index_mut(0);
            assert_eq!(actual_external_data, expected_external_data);

            Ok(())
        }

        t(
            &Encoding::new(compression_header::encoding::codec::Byte::External {
                block_content_id: 1,
            }),
            b"ndls",
            &[],
            b"ndls",
        )?;

        let mut core_data_writer = BitWriter::default();
        let mut external_data_writers = ExternalDataWriters::new();

        // missing data series
        let codec = Byte::resolve(None, DataSeries::BamFlags, &external_data_writers);
        assert!(matches!(
            codec.encode_extend(&mut core_data_writer, &mut external_data_writers, &[]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(compression_header::encoding::codec::Byte::External {
            block_content_id: 1,
        });
        let codec = Byte::resolve(
            Some(&encoding),
            DataSeries::BamFlags,
            &external_data_writers,
        );
        assert!(matches!(
            codec.encode_extend(&mut core_data_writer, &mut external_data_writers, &[]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
