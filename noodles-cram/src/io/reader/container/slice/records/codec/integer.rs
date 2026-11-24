use std::io;

use crate::{
    container::{
        block,
        compression_header::{self, Encoding, data_series_encodings::DataSeries},
    },
    huffman::CanonicalHuffmanDecoder,
    io::{
        BitReader,
        reader::{
            container::slice::records::{ExternalDataReaders, ReadRecordError},
            num::read_itf8,
        },
    },
};

#[derive(Clone, Copy)]
enum Integer<'ch> {
    External(usize),
    Constant(i32),
    Huffman(&'ch CanonicalHuffmanDecoder),
    Beta { offset: i32, len: u32 },
    Gamma { offset: i32 },
    Unsupported(&'ch compression_header::encoding::codec::Integer),
    MissingDataSeries(DataSeries),
    MissingExternalBlock(block::ContentId),
}

impl<'ch> Integer<'ch> {
    fn resolve(
        encoding: Option<&'ch Encoding<compression_header::encoding::codec::Integer>>,
        data_series: DataSeries,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match encoding {
            Some(encoding) => Self::from_codec(encoding.get(), external_data_readers),
            None => Self::MissingDataSeries(data_series),
        }
    }

    fn from_codec(
        codec: &'ch compression_header::encoding::codec::Integer,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match codec {
            compression_header::encoding::codec::Integer::External { block_content_id } => {
                match external_data_readers.get_index_of(block_content_id) {
                    Some(i) => Self::External(i),
                    None => Self::MissingExternalBlock(*block_content_id),
                }
            }
            compression_header::encoding::codec::Integer::Huffman {
                alphabet, decoder, ..
            } => match alphabet.as_slice() {
                [n] => Self::Constant(*n),
                _ => Self::Huffman(decoder),
            },
            compression_header::encoding::codec::Integer::Beta { offset, len } => Self::Beta {
                offset: *offset,
                len: *len,
            },
            compression_header::encoding::codec::Integer::Gamma { offset } => {
                Self::Gamma { offset: *offset }
            }
            _ => Self::Unsupported(codec),
        }
    }

    fn decode<'de>(
        self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<i32> {
        match self {
            Self::External(i) => read_itf8(external_data_readers.get_index_mut(i)),
            Self::Constant(n) => Ok(n),
            Self::Huffman(decoder) => decoder.decode(core_data_reader),
            Self::Beta { offset, len } => core_data_reader.read_i32(len).map(|i| i - offset),
            Self::Gamma { offset } => {
                let mut n = 0;

                while core_data_reader.read_bit()? == 0 {
                    n += 1;
                }

                let m = core_data_reader.read_i32(n)?;
                let x = (1 << n) + m;

                Ok(x - offset)
            }
            Self::Unsupported(codec) => todo!("Integer::decode: {codec:?}"),
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(id)),
        }
    }
}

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        fn t(
            core_data: Option<&[u8]>,
            encoding: &Encoding<compression_header::encoding::codec::Integer>,
            expected: i32,
        ) -> io::Result<()> {
            let core_data = core_data.unwrap_or(&[0b10000000]);
            let mut core_data_reader = BitReader::new(core_data);

            let external_data = [0x0d];
            let mut external_data_readers = ExternalDataReaders::new();
            external_data_readers.insert(1, &external_data[..]);

            let codec = Integer::from_codec(encoding.get(), &external_data_readers);
            let actual = codec.decode(&mut core_data_reader, &mut external_data_readers)?;

            assert_eq!(actual, expected);

            Ok(())
        }

        t(
            None,
            &Encoding::new(compression_header::encoding::codec::Integer::External {
                block_content_id: 1,
            }),
            13,
        )?;
        t(
            None,
            &Encoding::new(compression_header::encoding::codec::Integer::huffman(
                vec![0x4e],
                vec![0],
            )),
            0x4e,
        )?;
        t(
            None,
            &Encoding::new(compression_header::encoding::codec::Integer::huffman(
                vec![0x4e, 0x44, 0x4c],
                vec![1, 2, 2],
            )),
            0x44,
        )?;
        t(
            None,
            &Encoding::new(compression_header::encoding::codec::Integer::Beta {
                offset: 1,
                len: 3,
            }),
            3,
        )?;
        t(
            Some(&[0b00011010]),
            &Encoding::new(compression_header::encoding::codec::Integer::Gamma { offset: 5 }),
            8,
        )?;

        let mut core_data_reader = BitReader::new(&[]);
        let mut external_data_readers = ExternalDataReaders::new();

        // missing data series
        let codec = Integer::resolve(None, DataSeries::BamFlags, &external_data_readers);
        assert!(matches!(
            codec.decode(&mut core_data_reader, &mut external_data_readers),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // missing external block
        let encoding = Encoding::new(compression_header::encoding::codec::Integer::External {
            block_content_id: 1,
        });
        let codec = Integer::resolve(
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
