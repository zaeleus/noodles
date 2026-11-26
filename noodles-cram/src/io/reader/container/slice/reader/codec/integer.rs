use std::io;

use super::{huffman, missing_data_series_encoding, missing_external_block};
use crate::{
    container::{
        block,
        compression_header::{self, Encoding, data_series_encodings::DataSeries},
    },
    io::{
        BitReader,
        reader::{container::slice::reader::ExternalDataReaders, num::read_itf8},
    },
};

#[derive(Clone)]
pub(crate) enum Integer {
    External(usize),
    Constant(i32),
    Golomb { offset: i32, m: u32 },
    Huffman(Box<huffman::Decoder>),
    Beta { offset: i32, len: u32 },
    Subexp { offset: i32, k: u32 },
    GolombRice { offset: i32, log2_m: u32 },
    Gamma { offset: i32 },
    MissingDataSeries(DataSeries),
    MissingExternalBlock(block::ContentId),
}

impl Integer {
    pub(crate) fn resolve(
        encoding: Option<&Encoding<compression_header::encoding::codec::Integer>>,
        data_series: DataSeries,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match encoding {
            Some(encoding) => Self::from_codec(encoding.get(), external_data_readers),
            None => Self::MissingDataSeries(data_series),
        }
    }

    pub(super) fn from_codec(
        codec: &compression_header::encoding::codec::Integer,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        match codec {
            compression_header::encoding::codec::Integer::External { block_content_id } => {
                match external_data_readers.get_index_of(block_content_id) {
                    Some(i) => Self::External(i),
                    None => Self::MissingExternalBlock(*block_content_id),
                }
            }
            compression_header::encoding::codec::Integer::Golomb { offset, m } => Self::Golomb {
                offset: *offset,
                m: *m,
            },
            compression_header::encoding::codec::Integer::Huffman { alphabet, bit_lens } => {
                match alphabet.as_slice() {
                    [n] => Self::Constant(*n),
                    _ => {
                        let decoder = huffman::Decoder::new(alphabet, bit_lens);
                        Self::Huffman(Box::new(decoder))
                    }
                }
            }
            compression_header::encoding::codec::Integer::Beta { offset, len } => Self::Beta {
                offset: *offset,
                len: *len,
            },
            compression_header::encoding::codec::Integer::Subexp { offset, k } => Self::Subexp {
                offset: *offset,
                k: *k,
            },
            compression_header::encoding::codec::Integer::GolombRice { offset, log2_m } => {
                Self::GolombRice {
                    offset: *offset,
                    log2_m: *log2_m,
                }
            }
            compression_header::encoding::codec::Integer::Gamma { offset } => {
                Self::Gamma { offset: *offset }
            }
        }
    }

    pub(crate) fn decode<'de>(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<i32> {
        match self {
            Self::External(i) => read_itf8(external_data_readers.get_index_mut(*i)),
            Self::Constant(n) => Ok(*n),
            Self::Golomb { offset, m } => decode_golomb(core_data_reader, *offset, *m),
            Self::Huffman(decoder) => decoder.decode(core_data_reader),
            Self::Beta { offset, len } => decode_beta(core_data_reader, *offset, *len),
            Self::Subexp { offset, k } => decode_subexp(core_data_reader, *offset, *k),
            Self::GolombRice { offset, log2_m } => {
                decode_golomb_rice(core_data_reader, *offset, *log2_m)
            }
            Self::Gamma { offset } => decode_gamma(core_data_reader, *offset),
            Self::MissingDataSeries(data_series) => Err(missing_data_series_encoding(*data_series)),
            Self::MissingExternalBlock(id) => Err(missing_external_block(*id)),
        }
    }
}

fn decode_golomb(core_data_reader: &mut BitReader<'_>, offset: i32, m: u32) -> io::Result<i32> {
    if m == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid Golomb parameter m",
        ));
    }

    let mut q = 0;

    while core_data_reader.read_bit()? == 1 {
        q += 1;
    }

    // b = ceil(log2(M))
    let b = u32::BITS - (m - 1).leading_zeros();

    let r = if b == 0 {
        0
    } else {
        let c = (1 << b) - m;

        let mut r = core_data_reader.read_u32(b - 1)?;

        if r >= c {
            let x = core_data_reader.read_bit().map(u32::from)?;
            r = (r * 2) + x - c;
        }

        r
    };

    // n = q * m + r - offset
    i64::from(q)
        .checked_mul(i64::from(m))
        .and_then(|n| n.checked_add(i64::from(r)))
        .and_then(|n| n.checked_sub(i64::from(offset)))
        .and_then(|n| i32::try_from(n).ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "Golomb value overflow"))
}

fn decode_beta(core_data_reader: &mut BitReader<'_>, offset: i32, len: u32) -> io::Result<i32> {
    let n = core_data_reader.read_i32(len)?;
    Ok(n - offset)
}

fn decode_subexp(core_data_reader: &mut BitReader<'_>, offset: i32, k: u32) -> io::Result<i32> {
    let mut u = 0;

    while core_data_reader.read_bit()? == 1 {
        u += 1;
    }

    let n = if u == 0 {
        core_data_reader.read_i32(k)?
    } else {
        let len = u + k - 1;
        let x = core_data_reader.read_i32(len)?;
        (1 << len) + x
    };

    Ok(n - offset)
}

fn decode_golomb_rice(
    core_data_reader: &mut BitReader<'_>,
    offset: i32,
    log2_m: u32,
) -> io::Result<i32> {
    let mut q = 0;

    while core_data_reader.read_bit()? == 1 {
        q += 1;
    }

    let r = core_data_reader.read_u32(log2_m)?;

    // n = q * 2^log2(m) + r - offset
    i64::from(q)
        .checked_mul(1 << log2_m)
        .and_then(|n| n.checked_add(i64::from(r)))
        .and_then(|n| n.checked_sub(i64::from(offset)))
        .and_then(|n| i32::try_from(n).ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "Golomb-Rice value overflow"))
}

fn decode_gamma(core_data_reader: &mut BitReader<'_>, offset: i32) -> io::Result<i32> {
    let mut n = 0;

    while core_data_reader.read_bit()? == 0 {
        n += 1;
    }

    let m = core_data_reader.read_i32(n)?;
    let x = (1 << n) + m;

    Ok(x - offset)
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
            Some(&[0b01000000]),
            &Encoding::new(compression_header::encoding::codec::Integer::Golomb {
                offset: 0,
                m: 10,
            }),
            4,
        )?;
        t(
            None,
            &Encoding::new(compression_header::encoding::codec::Integer::Huffman {
                alphabet: vec![0x4e],
                bit_lens: vec![0],
            }),
            0x4e,
        )?;
        t(
            None,
            &Encoding::new(compression_header::encoding::codec::Integer::Huffman {
                alphabet: vec![0x4e, 0x44, 0x4c],
                bit_lens: vec![1, 2, 2],
            }),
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
            Some(&[0b10110000]),
            &Encoding::new(compression_header::encoding::codec::Integer::Subexp {
                offset: 0,
                k: 2,
            }),
            7,
        )?;
        t(
            Some(&[0b00000000]),
            &Encoding::new(compression_header::encoding::codec::Integer::GolombRice {
                offset: 0,
                log2_m: 0,
            }),
            0,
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

    #[test]
    fn test_decode_golomb() -> io::Result<()> {
        fn t(src: &[u8], offset: i32, m: u32, expected: i32) -> io::Result<()> {
            let mut core_data_reader = BitReader::new(src);
            let actual = decode_golomb(&mut core_data_reader, offset, m)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        // § 13.8.4 "DEPRECATED: Golomb coding: codec ID 2: Examples" (2025-06-04)
        t(&[0b00000000], 0, 10, 0)?;
        t(&[0b01000000], 0, 10, 4)?;
        t(&[0b10000000], 0, 10, 10)?;
        t(&[0b11011000], 0, 10, 26)?;
        t(&[0b11110010], 0, 10, 42)?;

        t(&[0b10000000], 2, 10, 8)?;

        let mut core_data_reader = BitReader::new(&[]);
        assert!(matches!(
            decode_golomb(&mut core_data_reader, 0, 10),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        // m = 0
        let mut core_data_reader = BitReader::new(&[0b00000000]);
        assert!(matches!(
            decode_golomb(&mut core_data_reader, 0, 0),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_decode_beta() -> io::Result<()> {
        fn t(src: &[u8], offset: i32, len: u32, expected: i32) -> io::Result<()> {
            let mut core_data_reader = BitReader::new(src);
            let actual = decode_beta(&mut core_data_reader, offset, len)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        // § 13.5.3 "Beta coding: codec ID 6: Examples" (2025-06-04)
        t(&[0b00000000], -10, 3, 10)?;
        t(&[0b00100000], -10, 3, 11)?;
        t(&[0b01000000], -10, 3, 12)?;
        t(&[0b01100000], -10, 3, 13)?;
        t(&[0b10000000], -10, 3, 14)?;
        t(&[0b10100000], -10, 3, 15)?;

        Ok(())
    }

    #[test]
    fn test_decode_subexp() -> io::Result<()> {
        fn t(src: &[u8], offset: i32, k: u32, expected: i32) -> io::Result<()> {
            let mut core_data_reader = BitReader::new(src);
            let actual = decode_subexp(&mut core_data_reader, offset, k)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        // § 13.6.4 "Subexponential coding: codec ID 7: Examples" (2025-06-04)
        let srcs = [
            [0b00000000, 0b00000000, 0b00000000],
            [0b10000000, 0b01000000, 0b00100000],
            [0b11000000, 0b10000000, 0b01000000],
            [0b11010000, 0b10100000, 0b01100000],
            [0b11100000, 0b11000000, 0b10000000],
            [0b11100100, 0b11001000, 0b10010000],
            [0b11101000, 0b11010000, 0b10100000],
            [0b11101100, 0b11011000, 0b10110000],
            [0b11110000, 0b11100000, 0b11000000],
            [0b11110001, 0b11100010, 0b11000100],
            [0b11110010, 0b11100100, 0b11001000],
        ];

        for (bufs, n) in srcs.iter().zip(0..) {
            for (&b, k) in bufs.iter().zip(0..) {
                t(&[b], 0, k, n)?
            }
        }

        t(&[0b11110010], 2, 0, 8)?;

        let mut core_data_reader = BitReader::new(&[]);
        assert!(matches!(
            decode_subexp(&mut core_data_reader, 0, 0),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        // k > 31
        let mut core_data_reader = BitReader::new(&[0b00000000]);
        assert!(matches!(
            decode_subexp(&mut core_data_reader, 0, 32),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_decode_golomb_rice() -> io::Result<()> {
        fn t(src: &[u8], offset: i32, log2_m: u32, expected: i32) -> io::Result<()> {
            let mut core_data_reader = BitReader::new(src);
            let actual = decode_golomb_rice(&mut core_data_reader, offset, log2_m)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        t(&[0b00000000], 0, 0, 0)?;
        t(&[0b10000000], 0, 0, 1)?;
        t(&[0b11000000], 0, 0, 2)?;
        t(&[0b11000000], 1, 0, 1)?;

        t(&[0b00000000], 0, 1, 0)?;
        t(&[0b01000000], 0, 1, 1)?;
        t(&[0b10000000], 0, 1, 2)?;

        t(&[0b00000000], 0, 2, 0)?;
        t(&[0b01100000], 0, 2, 3)?;
        t(&[0b10010000], 0, 2, 5)?;

        let mut core_data_reader = BitReader::new(&[]);
        assert!(matches!(
            decode_golomb_rice(&mut core_data_reader, 0, 1),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    #[test]
    fn test_decode_gamma() -> io::Result<()> {
        fn t(src: &[u8], offset: i32, expected: i32) -> io::Result<()> {
            let mut core_data_reader = BitReader::new(src);
            let actual = decode_gamma(&mut core_data_reader, offset)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        // § 13.7.4 "Gamma coding: codec ID 9: Examples" (2025-06-04)
        t(&[0b10000000], 0, 1)?;
        t(&[0b01000000], 0, 2)?;
        t(&[0b01100000], 0, 3)?;
        t(&[0b00100000], 0, 4)?;

        Ok(())
    }
}
