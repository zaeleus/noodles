pub mod bit_pack;
mod order_0;
mod order_1;
mod rle;
mod stripe;

use std::{
    borrow::Cow,
    cell::Cell,
    io::{self, Write},
    mem,
};

use super::{ALPHABET_SIZE, Flags};
use crate::io::writer::num::{write_u8, write_u32_le, write_uint7};

// § 3 "rANS Nx16" (2023-03-15): "The lower-bound and initial encoder state _L_ is [...] 0x8000."
const LOWER_BOUND: u32 = 0x8000;

/// Encodes a buffer as a rANS Nx16 stream.
///
/// # Examples
///
/// ```
/// use noodles_cram::codecs::rans_nx16::{Flags, decode, encode};
///
/// let src = encode(Flags::empty(), b"noodles")?;
/// assert_eq!(decode(&src, 7)?, b"noodles");
/// # Ok::<_, std::io::Error>(())
/// ```
pub fn encode(mut flags: Flags, src: &[u8]) -> io::Result<Vec<u8>> {
    let mut src = Cow::from(src);
    let mut dst = Vec::new();

    write_flags(&mut dst, flags)?;

    if flags.has_uncompressed_size() {
        write_uncompressed_size(&mut dst, src.len())?;
    }

    let state_count = flags.state_count();

    if flags.is_striped() {
        let buf = stripe::encode(&src)?;
        dst.extend(&buf);
        return Ok(dst);
    }

    if flags.is_bit_packed() {
        match bit_pack::build_context(&src) {
            Ok(ctx) => {
                src = Cow::from(bit_pack::encode(&src, &ctx));
                bit_pack::write_context(&mut dst, &ctx, src.len())?;
            }
            Err(
                bit_pack::context::BuildContextError::EmptyAlphabet
                | bit_pack::context::BuildContextError::TooManySymbols(_),
            ) => {
                flags.remove(Flags::PACK);
                dst[0] = u8::from(flags);
            }
        }
    }

    if flags.is_rle() {
        match rle::build_context(&src) {
            Ok(mut ctx) => {
                src = rle::encode(&src, &mut ctx).map(Cow::from)?;
                rle::write_context(&mut dst, &ctx, src.len())?;
            }
            Err(rle::context::BuildContextError::EmptyAlphabet) => {
                flags.remove(Flags::RLE);
                dst[0] = u8::from(flags);
            }
        }
    }

    if src.len() < state_count {
        flags.remove(Flags::ORDER);
        flags.insert(Flags::CAT);
        dst[0] = u8::from(flags);
    }

    if flags.is_uncompressed() {
        dst.write_all(&src)?;
    } else if flags.order() == 0 {
        let ctx = order_0::build_context(&src);
        order_0::write_context(&mut dst, &ctx)?;
        order_0::encode(&src, &ctx, state_count, &mut dst)?;
    } else {
        let ctx = order_1::build_context(&src, state_count);
        order_1::write_context(&mut dst, &ctx)?;
        order_1::encode(&src, &ctx, state_count, &mut dst)?;
    }

    Ok(dst)
}

fn write_flags(dst: &mut Vec<u8>, flags: Flags) -> io::Result<()> {
    write_u8(dst, u8::from(flags))
}

fn write_uncompressed_size(dst: &mut Vec<u8>, size: usize) -> io::Result<()> {
    let n = u32::try_from(size).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    write_uint7(dst, n)
}

fn write_states(dst: &mut Vec<u8>, states: &[u32]) -> io::Result<()> {
    for &state in states {
        write_u32_le(dst, state)?;
    }

    Ok(())
}

fn write_alphabet(dst: &mut Vec<u8>, alphabet: &[bool; ALPHABET_SIZE]) -> io::Result<()> {
    const NUL: u8 = 0x00;

    let mut iter = alphabet.iter().enumerate();
    let mut prev_sym = None;

    while let Some((sym, &a)) = iter.next() {
        if !a {
            continue;
        }

        // SAFETY: `sym < ALPHABET_SIZE`.
        write_u8(dst, sym as u8)?;

        if sym > 0 && prev_sym == Some(sym - 1) {
            let i = sym + 1;

            let len = alphabet[i..]
                .iter()
                .position(|&b| !b)
                .unwrap_or(ALPHABET_SIZE - i);

            // SAFETY: `len < ALPHABET_SIZE`.
            write_u8(dst, len as u8)?;
            for _ in iter.by_ref().take(len) {}
        }

        prev_sym = Some(sym);
    }

    write_u8(dst, NUL)?;

    Ok(())
}

/// A symbol's encoding step with a precomputed reciprocal of its frequency, so that encoding
/// multiplies instead of divides.
///
/// This is taken from pasta (<https://github.com/DylanCosto/pasta>), which follows ryg_rans'
/// `RansEncSymbol`. It gives the same states as dividing by the frequency.
#[derive(Clone, Copy, Debug, Default)]
struct EncodingSymbol {
    x_max: u32,
    rcp_freq: u32,
    bias: u32,
    cmpl_freq: u16,
    rcp_shift: u16,
}

impl EncodingSymbol {
    /// Creates the step of a symbol with frequency `f` (> 0) and cumulative frequency `g`, where
    /// the frequencies sum to `1 << bits` (<= 2^12).
    fn new(f: u32, g: u32, bits: u32) -> Self {
        let x_max = (1 << (31 - bits)) * f;
        let cmpl_freq = ((1 << bits) - f) as u16;

        if f < 2 {
            Self {
                x_max,
                rcp_freq: u32::MAX,
                bias: g + (1 << bits) - 1,
                cmpl_freq,
                rcp_shift: 0,
            }
        } else {
            let shift = 32 - (f - 1).leading_zeros();
            let rcp_freq = (1u64 << (shift + 31)).div_ceil(u64::from(f));

            Self {
                x_max,
                rcp_freq: rcp_freq as u32,
                bias: g,
                cmpl_freq,
                rcp_shift: (shift - 1) as u16,
            }
        }
    }

    /// Renormalizes the state `x`, writing to `dst`, and encodes the symbol.
    ///
    /// A state is < 2^31 and `x_max` >= 2^19, so renormalization shifts out at most one word.
    /// Whether it does is hard to predict, so this does not branch on it.
    fn put(&self, x: u32, dst: &mut ReverseWriter) -> u32 {
        let is_renormalized = x >= self.x_max;
        dst.push_if(is_renormalized, x as u16);
        let x = if is_renormalized { x >> 16 } else { x };

        let q = ((u64::from(x) * u64::from(self.rcp_freq)) >> 32) as u32 >> self.rcp_shift;
        x + self.bias + q * u32::from(self.cmpl_freq)
    }
}

thread_local! {
    /// The buffer of the last [`ReverseWriter`] on this thread, so that the next one does not
    /// allocate and zero a new one for each block.
    static SCRATCH: Cell<Vec<u8>> = const { Cell::new(Vec::new()) };
}

/// A writer of 16-bit little-endian words from the end of a buffer toward its start.
///
/// Encoders emit words last first, so writing them backward puts them in order without
/// reversing them. This is taken from pasta (<https://github.com/DylanCosto/pasta>).
struct ReverseWriter {
    buf: Vec<u8>,
    end: usize,
    pos: usize,
}

impl ReverseWriter {
    /// Creates a writer for the words of encoding `len` symbols.
    ///
    /// Each symbol writes at most one word, and one word of slack lets [`Self::push_if`] always
    /// store before the last word.
    fn for_symbols(len: usize) -> Self {
        let end = 2 * (len + 1);
        let mut buf = SCRATCH.take();

        if buf.len() < end {
            buf.resize(end, 0);
        }

        Self { buf, end, pos: end }
    }

    /// Writes `n` if `is_written`.
    ///
    /// The word is stored either way but only kept if `is_written`, which avoids a branch that
    /// is hard to predict.
    fn push_if(&mut self, is_written: bool, n: u16) {
        self.buf[self.pos - 2..self.pos].copy_from_slice(&n.to_le_bytes());
        self.pos -= 2 * usize::from(is_written);
    }

    fn as_slice(&self) -> &[u8] {
        &self.buf[self.pos..self.end]
    }
}

impl Drop for ReverseWriter {
    fn drop(&mut self) {
        SCRATCH.set(mem::take(&mut self.buf));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode_order_0() -> io::Result<()> {
        let actual = encode(Flags::empty(), b"noodles")?;

        let expected = [
            0x00, // flags = {empty}
            0x07, // uncompressed len = 7
            0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x84, 0x49, 0x84, 0x49, 0x84,
            0x49, 0x84, 0x49, 0x89, 0x13, 0x84, 0x49, 0x1b, 0xa7, 0x18, 0x00, 0xe9, 0x4a, 0x0c,
            0x00, 0x31, 0x6d, 0x0c, 0x00, 0x08, 0x80, 0x03, 0x00,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encode_order_1() -> io::Result<()> {
        let actual = encode(Flags::ORDER, b"noodles")?;

        let expected = [
            0x01, 0x07, 0xc0, 0x00, 0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x00,
            0x00, 0x88, 0x00, 0x00, 0x01, 0x88, 0x00, 0x90, 0x00, 0x00, 0x00, 0x00, 0x02, 0xa0,
            0x00, 0x00, 0x02, 0x00, 0x05, 0xa0, 0x00, 0x00, 0x01, 0xa0, 0x00, 0x00, 0x03, 0x00,
            0x04, 0xa0, 0x00, 0x00, 0x00, 0x00, 0x00, 0x90, 0x00, 0x00, 0x02, 0x90, 0x00, 0x00,
            0x00, 0x00, 0x06, 0x00, 0x04, 0x02, 0x00, 0x00, 0x08, 0x01, 0x00, 0x00, 0x08, 0x01,
            0x00, 0x00, 0x00, 0x02, 0x00,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encode_stripe() -> io::Result<()> {
        let actual = encode(Flags::STRIPE, b"noodles")?;

        let expected = [
            0x08, // flags = STRIPE
            0x07, // uncompressed len = 7
            0x04, // chunk count = 4
            0x03, 0x03, 0x03, 0x02, // compressed sizes = [3, 3, 3, 2]
            0x30, 0x6e, 0x6c, // chunks[0]
            0x30, 0x6f, 0x65, // chunks[1]
            0x30, 0x6f, 0x73, // chunks[2]
            0x30, 0x64, // chunks[3]
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encode_uncompressed() -> io::Result<()> {
        let actual = encode(Flags::CAT, b"noodles")?;

        let expected = [
            0x20, // flags = CAT
            0x07, // uncompressed len = 7
            0x6e, 0x6f, 0x6f, 0x64, 0x6c, 0x65, 0x73,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encode_rle() -> io::Result<()> {
        let actual = encode(Flags::CAT | Flags::RLE, b"noooooooodles")?;

        let expected = [
            0x60, // flags = CAT | RLE
            0x0d, // uncompressed length = 13
            0x07, 0x06, 0x01, 0x6f, 0x07, 0x6e, 0x6f, 0x64, 0x6c, 0x65, 0x73,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encode_pack() -> io::Result<()> {
        let actual = encode(Flags::PACK, b"noodles")?;

        let expected = [
            0x80, // flags = PACK
            0x07, // uncompressed len = 7
            0x06, 0x64, 0x65, 0x6c, 0x6e, 0x6f, 0x73, 0x04, 0x04, 0x05, 0x00, 0x12, 0x43, 0x00,
            0x88, 0x00, 0x88, 0x00, 0x88, 0x00, 0x88, 0x00, 0x00, 0x0c, 0x02, 0x00, 0x00, 0x00,
            0x02, 0x00, 0x00, 0x08, 0x02, 0x00, 0x00, 0x04, 0x02, 0x00,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encoding_symbol_put() {
        fn state_step(s: u32, f: u32, g: u32, bits: u32) -> u32 {
            let (q, r) = (s / f, s % f);
            (q << bits) + r + g
        }

        fn state_renormalize(mut s: u32, f: u32, bits: u32, dst: &mut Vec<u8>) -> u32 {
            while s >= (1 << (31 - bits)) * f {
                dst.extend((s as u16).to_le_bytes());
                s >>= 16;
            }

            s
        }

        for bits in [10, 12] {
            let total = 1 << bits;

            for f in [1, 2, 3, 7, 100, 1000, total / 2, total - 1, total] {
                let g = (total - f) / 2;
                let symbol = EncodingSymbol::new(f, g, bits);

                // The lower bound, the largest state, and the states at and around `x_max`.
                let x_max = (1 << (31 - bits)) * f;
                let states = [LOWER_BOUND, 0x12345, (1 << 31) - 1, x_max - 1, x_max];

                for x in states.into_iter().filter(|&x| x < 1 << 31) {
                    let mut expected_dst = Vec::new();
                    let mut actual_dst = ReverseWriter::for_symbols(1);
                    let s = state_renormalize(x, f, bits, &mut expected_dst);
                    let expected = state_step(s, f, g, bits);

                    assert_eq!(
                        symbol.put(x, &mut actual_dst),
                        expected,
                        "f = {f}, x = {x:#x}"
                    );
                    assert_eq!(actual_dst.as_slice(), expected_dst);
                }
            }
        }
    }

    #[test]
    fn test_write_alphabet() -> io::Result<()> {
        const NUL: u8 = 0x00;

        fn t(src: &[u8], expected: &[u8]) -> io::Result<()> {
            let mut alphabet = [false; ALPHABET_SIZE];

            for &sym in src {
                alphabet[usize::from(sym)] = true;
            }

            let mut actual = Vec::new();
            write_alphabet(&mut actual, &alphabet)?;

            assert_eq!(actual, expected);

            Ok(())
        }

        t(b"abracadabra", &[b'a', b'b', 0x02, b'r', NUL])?;
        t(&[0x01], &[0x01, NUL])?;
        t(&[0xfd, 0xfe, 0xff], &[0xfd, 0xfe, 0x01, NUL])?;

        Ok(())
    }
}
