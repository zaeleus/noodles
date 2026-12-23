use std::{borrow::Cow, io};

use super::{huffman, missing_data_series_encoding, missing_external_block, unexpected_eof};
use crate::{
    container::{
        block,
        compression_header::{self, Encoding, data_series_encodings::DataSeries},
    },
    io::{BitReader, reader::container::slice::reader::ExternalDataReaders},
};

#[derive(Clone)]
pub(crate) enum Byte {
    External(usize),
    Constant(u8),
    Huffman(Box<huffman::Decoder>),
    MissingDataSeries(DataSeries),
    MissingExternalBlock(block::ContentId),
}

impl Byte {
    pub(crate) fn resolve(
        encoding: Option<&Encoding<compression_header::encoding::codec::Byte>>,
        data_series: DataSeries,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match encoding {
            Some(encoding) => Self::from_codec(encoding.get(), external_data_readers),
            None => Self::MissingDataSeries(data_series),
        }
    }

    pub(super) fn from_codec(
        codec: &compression_header::encoding::codec::Byte,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match codec {
            compression_header::encoding::codec::Byte::External { block_content_id } => {
                match external_data_readers.get_index_of(block_content_id) {
                    Some(i) => Self::External(i),
                    None => Self::MissingExternalBlock(*block_content_id),
                }
            }
            compression_header::encoding::codec::Byte::Huffman { alphabet, bit_lens } => {
                match alphabet.as_slice() {
                    [n] => Self::Constant(*n as u8),
                    _ => {
                        let decoder = huffman::Decoder::new(alphabet, bit_lens);
                        Self::Huffman(Box::new(decoder))
                    }
                }
            }
        }
    }

    pub(crate) fn decode<'de>(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<u8> {
        match self {
            Self::External(i) => {
                let src = external_data_readers.get_index_mut(*i);
                let n = src.split_off_first().ok_or_else(unexpected_eof)?;
                Ok(*n)
            }
            Self::Constant(n) => Ok(*n),
            Self::Huffman(decoder) => decoder.decode(core_data_reader).map(|i| i as u8),
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(*data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(*id)),
        }
    }

    pub(crate) fn decode_take<'de>(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
        len: usize,
    ) -> io::Result<Cow<'de, [u8]>> {
        if len == 0 {
            return Ok(Cow::from(&[]));
        }

        match self {
            Self::External(i) => {
                let src = external_data_readers.get_index_mut(*i);
                let buf = src.split_off(..len).ok_or_else(unexpected_eof)?;
                Ok(Cow::from(buf))
            }
            Self::Constant(n) => Ok(Cow::from(vec![*n; len])),
            Self::Huffman(decoder) => (0..len)
                .map(|_| decoder.decode(core_data_reader).map(|i| i as u8))
                .collect::<io::Result<Vec<_>>>()
                .map(Cow::from),
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(*data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(*id)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        fn t(
            encoding: &Encoding<compression_header::encoding::codec::Byte>,
            expected: u8,
        ) -> io::Result<()> {
            let core_data = [0b10000000];
            let mut core_data_reader = BitReader::new(&core_data);

            let external_data = [0x0d];
            let mut external_data_readers = ExternalDataReaders::new();
            external_data_readers.insert(1, &external_data[..]);

            let codec = Byte::from_codec(encoding.get(), &external_data_readers);
            let actual = codec.decode(&mut core_data_reader, &mut external_data_readers)?;

            assert_eq!(actual, expected);

            Ok(())
        }

        t(
            &Encoding::new(compression_header::encoding::codec::Byte::External {
                block_content_id: 1,
            }),
            0x0d,
        )?;
        t(
            &Encoding::new(compression_header::encoding::codec::Byte::Huffman {
                alphabet: vec![0x4e],
                bit_lens: vec![0],
            }),
            0x4e,
        )?;
        t(
            &Encoding::new(compression_header::encoding::codec::Byte::Huffman {
                alphabet: vec![0x4e, 0x44, 0x4c],
                bit_lens: vec![1, 2, 2],
            }),
            0x44,
        )?;

        let mut core_data_reader = BitReader::new(&[]);
        let mut external_data_readers = ExternalDataReaders::new();

        // missing data series
        let codec = Byte::resolve(None, DataSeries::BamFlags, &external_data_readers);
        assert!(matches!(
            codec.decode(&mut core_data_reader, &mut external_data_readers),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(compression_header::encoding::codec::Byte::External {
            block_content_id: 1,
        });
        let codec = Byte::resolve(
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

    #[test]
    fn test_decode_take() -> io::Result<()> {
        fn t(
            encoding: &Encoding<compression_header::encoding::codec::Byte>,
            len: usize,
            expected: &[u8],
        ) -> io::Result<()> {
            let core_data = [0b10000000];
            let mut core_data_reader = BitReader::new(&core_data);

            let external_data = b"ndls";
            let mut external_data_readers = ExternalDataReaders::new();
            external_data_readers.insert(1, &external_data[..]);

            let codec = Byte::from_codec(encoding.get(), &external_data_readers);
            let actual =
                codec.decode_take(&mut core_data_reader, &mut external_data_readers, len)?;

            assert_eq!(actual, expected);

            Ok(())
        }

        t(
            &Encoding::new(compression_header::encoding::codec::Byte::External {
                block_content_id: 1,
            }),
            0,
            b"",
        )?;
        t(
            &Encoding::new(compression_header::encoding::codec::Byte::External {
                block_content_id: 1,
            }),
            4,
            b"ndls",
        )?;
        t(
            &Encoding::new(compression_header::encoding::codec::Byte::Huffman {
                alphabet: vec![0x4e],
                bit_lens: vec![0],
            }),
            4,
            &[0x4e, 0x4e, 0x4e, 0x4e],
        )?;
        t(
            &Encoding::new(compression_header::encoding::codec::Byte::Huffman {
                alphabet: vec![0x4e, 0x44, 0x4c],
                bit_lens: vec![1, 2, 2],
            }),
            4,
            &[0x44, 0x4e, 0x4e, 0x4e],
        )?;

        let mut core_data_reader = BitReader::new(&[]);
        let mut external_data_readers = ExternalDataReaders::new();

        // missing data series
        let codec = Byte::resolve(None, DataSeries::BamFlags, &external_data_readers);
        assert_eq!(
            codec.decode_take(&mut core_data_reader, &mut external_data_readers, 0)?,
            &[][..]
        );
        assert!(matches!(
            codec.decode_take(&mut core_data_reader, &mut external_data_readers, 4),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(compression_header::encoding::codec::Byte::External {
            block_content_id: 1,
        });
        let codec = Byte::resolve(
            Some(&encoding),
            DataSeries::BamFlags,
            &external_data_readers,
        );
        assert_eq!(
            codec.decode_take(&mut core_data_reader, &mut external_data_readers, 0)?,
            &[][..]
        );
        assert!(matches!(
            codec.decode_take(&mut core_data_reader, &mut external_data_readers, 4),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
