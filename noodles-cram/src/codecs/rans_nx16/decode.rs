pub mod bit_pack;
mod order_0;
mod order_1;
mod rle;
mod stripe;

use std::io;

use super::{ALPHABET_SIZE, Flags};
use crate::io::reader::num::{read_u8, read_u32_le, read_uint7_as};

pub fn decode(mut src: &[u8], mut uncompressed_size: usize) -> io::Result<Vec<u8>> {
    let flags = read_flags(&mut src)?;

    let state_count = flags.state_count();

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
        let (ctx, len) = rle::read_context(&mut src, state_count, uncompressed_size)?;
        uncompressed_size = len;
        Some(ctx)
    } else {
        None
    };

    let mut dst = vec![0; uncompressed_size];

    if flags.is_uncompressed() {
        dst.copy_from_slice(src);
    } else if flags.order() == 0 {
        order_0::decode(&mut src, &mut dst, state_count)?;
    } else {
        order_1::decode(&mut src, &mut dst, state_count)?;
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

fn read_alphabet(src: &mut &[u8]) -> io::Result<[bool; ALPHABET_SIZE]> {
    const NUL: u8 = 0x00;

    let mut alphabet = [false; ALPHABET_SIZE];

    let mut sym = read_u8(src)?;
    let mut prev_sym = sym;

    loop {
        alphabet[usize::from(sym)] = true;

        sym = read_u8(src)?;

        if sym == NUL {
            break;
        }

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            for _ in 0..len {
                alphabet[usize::from(sym)] = true;
                sym += 1;
            }
        }

        prev_sym = sym;
    }

    Ok(alphabet)
}

fn read_states(src: &mut &[u8], state_count: usize) -> io::Result<Vec<u32>> {
    (0..state_count).map(|_| read_u32_le(src)).collect()
}

fn state_cumulative_frequency(s: u32, bits: u32) -> u32 {
    s & ((1 << bits) - 1)
}

/// Fills the decoding table of one frequency distribution.
///
/// `symbols` and `steps` are indexed by cumulative frequency slot (`0..1 << bits`). `symbols[f]` is
/// the symbol whose cumulative frequency range holds `f`, the last symbol whose cumulative
/// frequency is not above `f`. `steps[f]` packs that symbol's frequency and `f`'s offset in its
/// range as `frequency << 16 | offset`, the two values a state step needs. One lookup per decoded
/// symbol then replaces a scan over the cumulative frequencies.
///
/// This follows the decoding tables of pasta (https://github.com/DylanCosto/pasta), which derives
/// from noodles.
fn build_symbol_table(
    frequencies: &[u32; ALPHABET_SIZE],
    cumulative_frequencies: &[u32; ALPHABET_SIZE],
    bits: u32,
    symbols: &mut [u8],
    steps: &mut [u32],
) -> io::Result<()> {
    let mut sym = 0;

    for ((f, s), t) in (0..).zip(symbols).zip(steps) {
        while sym < 255 && f >= cumulative_frequencies[usize::from(sym + 1)] {
            sym += 1;
        }

        let i = usize::from(sym);

        let frequency = u16::try_from(frequencies[i]).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid rANS Nx16 symbol frequency",
            )
        })?;

        let offset = f.wrapping_sub(cumulative_frequencies[i]) & 0xffff;

        *s = sym;
        *t = (u32::from(frequency) << 16) | offset;
    }

    debug_assert!(bits <= 16);

    Ok(())
}

fn state_step(s: u32, step: u32, bits: u32) -> u32 {
    (step >> 16) * (s >> bits) + (step & 0xffff)
}

fn state_renormalize(mut s: u32, src: &mut &[u8]) -> io::Result<u32> {
    if s < (1 << 15) {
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
    fn test_decode_with_a_frequency_over_u16_max() {
        const STATES: [u8; 16] = [0; 16];

        // order 0: uncompressed len = 1, alphabet = [a], frequencies = [70000]
        let mut order_0 = vec![0x00, 0x01, 0x61, 0x00, 0x84, 0xa2, 0x70];
        order_0.extend(STATES);

        // order 1: uncompressed len = 1, bits = 12, alphabet = [a], frequencies[a] = [70000]
        let mut order_1 = vec![0x01, 0x01, 0xc0, 0x61, 0x00, 0x84, 0xa2, 0x70];
        order_1.extend(STATES);

        for src in [order_0, order_1] {
            assert!(matches!(
                decode(&src, 0),
                Err(e) if e.kind() == io::ErrorKind::InvalidData
            ));
        }
    }
}
