pub mod bit_pack;
mod order_0;
mod order_1;
mod rle;
mod stripe;

use std::io;

use super::{ALPHABET_SIZE, Flags, LOWER_BOUND};
use crate::io::reader::num::{read_u8, read_u32_le, read_uint7_as};

pub fn decode(mut src: &[u8], mut uncompressed_size: usize) -> io::Result<Vec<u8>> {
    let flags = read_flags(&mut src)?;

    if flags.has_uncompressed_size() {
        uncompressed_size = read_uncompressed_size(&mut src)?;
    }

    if flags.is_striped() {
        return stripe::decode(&mut src, uncompressed_size);
    }

    let bit_pack_context = if flags.is_bit_packed() {
        let (ctx, len) = bit_pack::read_context(&mut src, uncompressed_size)?;
        uncompressed_size = len;
        Some(ctx)
    } else {
        None
    };

    let rle_context = if flags.is_rle() {
        let (ctx, len) = if flags.contains(Flags::N32) {
            rle::read_context::<32>(&mut src, uncompressed_size)?
        } else {
            rle::read_context::<4>(&mut src, uncompressed_size)?
        };

        uncompressed_size = len;
        Some(ctx)
    } else {
        None
    };

    let mut dst = if flags.is_uncompressed() {
        split_off(&mut src, uncompressed_size)?.to_vec()
    } else {
        let mut dst = vec![0; uncompressed_size];

        match (flags.order(), flags.contains(Flags::N32)) {
            (0, false) => order_0::decode::<4>(&mut src, &mut dst)?,
            (0, true) => order_0::decode::<32>(&mut src, &mut dst)?,
            (_, false) => order_1::decode::<4>(&mut src, &mut dst)?,
            (_, true) => order_1::decode::<32>(&mut src, &mut dst)?,
        }

        dst
    };

    if let Some(ctx) = rle_context {
        dst = rle::decode(&dst, &ctx)?;
    }

    if let Some(ctx) = bit_pack_context {
        dst = bit_pack::decode(&dst, &ctx)?;
    }

    Ok(dst)
}

fn read_flags(src: &mut &[u8]) -> io::Result<Flags> {
    read_u8(src).map(Flags::from)
}

fn read_uncompressed_size(src: &mut &[u8]) -> io::Result<usize> {
    read_uint7_as(src)
}

fn read_alphabet<'a>(src: &mut &[u8], dst: &'a mut [u8; ALPHABET_SIZE]) -> io::Result<&'a [u8]> {
    const NUL: u8 = 0x00;

    let mut sym = read_u8(src)?;
    let mut prev_sym = sym;
    let mut len = 0;

    loop {
        dst[len] = sym;
        len += 1;

        sym = read_u8(src)?;

        if sym == NUL {
            break;
        }

        if sym <= prev_sym {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid alphabet",
            ));
        }

        if sym - 1 == prev_sym {
            let run_len = read_u8(src)?;

            for _ in 0..run_len {
                dst[len] = sym;
                len += 1;

                sym = sym.checked_add(1).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid alphabet")
                })?;
            }
        }

        prev_sym = sym;
    }

    Ok(&dst[..len])
}

fn normalization_shift(sum: u32, bits: u32) -> io::Result<u32> {
    if sum == 0 || sum > (1 << bits) || !sum.is_power_of_two() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid frequency table",
        ));
    }

    Ok(bits - sum.trailing_zeros())
}

fn read_states<const N: usize>(src: &mut &[u8]) -> io::Result<[u32; N]> {
    let mut states = [0; N];

    for state in &mut states {
        let s = read_u32_le(src)?;

        if s < LOWER_BOUND {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid state"));
        }

        *state = s;
    }

    Ok(states)
}

fn state_cumulative_frequency(s: u32, bits: u32) -> u16 {
    (s & ((1 << bits) - 1)) as u16
}

fn state_step(s: u32, frequency: u16, offset: u16, bits: u32) -> u32 {
    u32::from(frequency) * (s >> bits) + u32::from(offset)
}

fn states_renormalize(states: &mut [u32; 4], buf: &[[u8; 2]; 4]) -> usize {
    let mut i = 0;

    for state in states {
        let n = u16::from_le_bytes(buf[i]);
        let next_state = (*state << 16) | u32::from(n);
        let m = usize::from(*state < LOWER_BOUND);
        *state = [*state, next_state][m];
        i += m;
    }

    i
}

fn state_renormalize(mut s: u32, src: &mut &[u8]) -> io::Result<u32> {
    if s < LOWER_BOUND {
        s = (s << 16) + read_u16_le(src).map(u32::from)?;
    }

    Ok(s)
}

fn read_u16_le(src: &mut &[u8]) -> io::Result<u16> {
    let (buf, rest) = src
        .split_first_chunk()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    *src = rest;

    Ok(u16::from_le_bytes(*buf))
}

fn split_off<'a>(src: &mut &'a [u8], len: usize) -> io::Result<&'a [u8]> {
    let (buf, rest) = src
        .split_at_checked(len)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    *src = rest;

    Ok(buf)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode_order_0() -> io::Result<()> {
        let src = [
            0x00, // flags = {empty}
            0x07, // uncompressed len = 7
            0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x01, 0x01, 0x01, 0x01, 0x03,
            0x01, 0x00, 0x26, 0x20, 0x00, 0x00, 0xb8, 0x0a, 0x00, 0x00, 0xd8, 0x0a, 0x00, 0x00,
            0x00, 0x04, 0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }

    #[test]
    fn test_decode_order_1() -> io::Result<()> {
        let src = [
            0x01, // flags = ORDER
            0x4d, // uncompressed len = 77
            0xa0, 0x00, 0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x00, 0x00, 0x01,
            0x01, 0x00, 0x00, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x0f, 0x00, 0x00, 0x01, 0x00,
            0x02, 0x00, 0x01, 0x0f, 0x00, 0x02, 0x01, 0x00, 0x01, 0x01, 0x0f, 0x00, 0x02, 0x00,
            0x03, 0x0f, 0x01, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x02, 0x0f, 0x00, 0x00, 0x00,
            0x05, 0x10, 0x80, 0x72, 0x60, 0x00, 0x80, 0x8b, 0x5f, 0x00, 0xc0, 0xb0, 0x60, 0x00,
            0x40, 0x49, 0x39, 0x00,
        ];

        assert_eq!(
            decode(&src, 0)?,
            b"nnnnnnnnnnnnooooooooooooooooddddddddddddddllllllllllllllleeeeeeeeeessssssssss"
        );

        Ok(())
    }

    #[test]
    fn test_decode_stripe() -> io::Result<()> {
        let src = [
            0x08, // flags = STRIPE
            0x07, // uncompressed len = 7
            0x04, 0x17, 0x17, 0x17, 0x15, 0x00, 0x02, 0x6c, 0x6e, 0x00, 0x01, 0x01, 0x00, 0x08,
            0x01, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00,
            0x00, 0x02, 0x65, 0x6f, 0x00, 0x01, 0x01, 0x00, 0x08, 0x01, 0x00, 0x00, 0x00, 0x01,
            0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x02, 0x6f, 0x73, 0x00,
            0x01, 0x01, 0x00, 0x00, 0x01, 0x00, 0x00, 0x08, 0x01, 0x00, 0x00, 0x80, 0x00, 0x00,
            0x00, 0x80, 0x00, 0x00, 0x00, 0x01, 0x64, 0x00, 0x01, 0x00, 0x80, 0x00, 0x00, 0x00,
            0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x02, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x22, 0x00, 0x81, 0x11, 0x01, 0x7f, 0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }

    #[test]
    fn test_decode_uncompressed() -> io::Result<()> {
        let src = [
            0x20, // flags = CAT
            0x07, // uncompressed len = 7
            0x6e, 0x6f, 0x6f, 0x64, 0x6c, 0x65, 0x73,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        // incomplete uncompressed data
        let src = [
            0x20, // flags = CAT
            0x07, // uncompressed len = 7
            0x6e, 0x6f,
        ];

        assert!(matches!(
            decode(&src, 0),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    #[test]
    fn test_decode_rle() -> io::Result<()> {
        let src = [
            0x40, // flags = RLE
            0x0d, // uncompressed len = 13
            0x06, 0x06, 0x17, 0x01, 0x07, 0x6f, 0x00, 0x02, 0x01, 0x01, 0x00, 0x00, 0x01, 0x00,
            0x00, 0x0c, 0x02, 0x00, 0x00, 0x08, 0x02, 0x00, 0x00, 0x80, 0x00, 0x00, 0x64, 0x65,
            0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x03, 0x01, 0x01, 0x01, 0x01, 0x01, 0x00,
            0x3a, 0x20, 0x00, 0x00, 0x7c, 0x20, 0x00, 0x00, 0x52, 0x01, 0x00, 0x00, 0x08, 0x04,
            0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noooooooodles");

        Ok(())
    }

    #[test]
    fn test_decode_bit_packing_with_6_symbols() -> io::Result<()> {
        let src = [
            0x80, // flags = PACK
            0x07, // uncompressed len = 7
            0x06, 0x64, 0x65, 0x6c, 0x6e, 0x6f, 0x73, 0x04, 0x04, 0x05, 0x00, 0x12, 0x43, 0x00,
            0x01, 0x01, 0x01, 0x01, 0x00, 0x0c, 0x02, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x08,
            0x02, 0x00, 0x00, 0x04, 0x02, 0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }

    #[test]
    fn test_read_alphabet() -> io::Result<()> {
        let mut buf = [0; ALPHABET_SIZE];

        let src = [
            0x00, // sym = 0
            0x00, // NUL
        ];
        assert_eq!(read_alphabet(&mut &src[..], &mut buf)?, &[0x00]);

        let src = [
            b'd', // sym = 'd'
            b'e', 0x00, // sym = 'e', run_len = 0
            b'l', // sym = 'l'
            b'n', // sym = 'n'
            b'o', 0x00, // sym = 'o', run_len = 0
            b's', // sym = 's'
            0x00, // NUL
        ];
        assert_eq!(read_alphabet(&mut &src[..], &mut buf)?, b"delnos");

        let src = [
            b'd', // sym = 'd'
            b'e', 0x02, // sym = 'e', run_len = 2
            0x00, // NUL
        ];
        assert_eq!(read_alphabet(&mut &src[..], &mut buf)?, b"defg");

        let src = [
            0x00, // sym = 0
            0x01, 0xfe, // sym = 1, run_len = 254
            0x00, // NUL
        ];
        let expected: Vec<_> = (0..=u8::MAX).collect();
        assert_eq!(read_alphabet(&mut &src[..], &mut buf)?, expected);

        // symbols out of order
        let src = [
            b'e', // sym = 'e'
            b'd', // sym = 'd'
            0x00, // NUL
        ];
        assert!(matches!(
            read_alphabet(&mut &src[..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // duplicate symbol
        let src = [
            b'd', // sym = 'd'
            b'd', // sym = 'd'
            0x00, // NUL
        ];
        assert!(matches!(
            read_alphabet(&mut &src[..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // symbol overflow
        let src = [
            0xfe, // sym = 254
            0xff, 0x01, // sym = 255, run_len = 1
            0x00, // NUL
        ];
        assert!(matches!(
            read_alphabet(&mut &src[..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_normalization_shift() -> io::Result<()> {
        assert_eq!(normalization_shift(1, 10)?, 10);
        assert_eq!(normalization_shift(256, 10)?, 2);
        assert_eq!(normalization_shift(1024, 10)?, 0);
        assert_eq!(normalization_shift(4096, 12)?, 0);

        // sum == 0
        assert!(matches!(
            normalization_shift(0, 10),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // sum > (1 << bits)
        assert!(matches!(
            normalization_shift(2048, 10),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // !sum.is_power_of_two()
        assert!(matches!(
            normalization_shift(3, 10),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
