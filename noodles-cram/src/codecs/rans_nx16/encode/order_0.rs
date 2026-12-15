use std::io;

use super::{Symbol, state_renormalize, states_renormalize, write_alphabet, write_states};
use crate::{
    codecs::rans_nx16::{ALPHABET_SIZE, LOWER_BOUND},
    io::writer::num::write_uint7,
};

type RawFrequencies = [u32; ALPHABET_SIZE];
type Frequencies = [u16; ALPHABET_SIZE];
type Symbols = [Symbol; ALPHABET_SIZE];

pub(super) struct Context {
    frequencies: Frequencies,
}

pub(super) fn build_context(src: &[u8]) -> Context {
    let raw_frequencies = build_raw_frequencies(src);
    let normalized_frequencies = normalize_frequencies(&raw_frequencies);

    Context {
        frequencies: normalized_frequencies,
    }
}

pub(super) fn write_context(dst: &mut Vec<u8>, ctx: &Context) -> io::Result<()> {
    let alphabet = build_alphabet(&ctx.frequencies);
    write_alphabet(dst, &alphabet)?;

    write_frequencies(dst, &ctx.frequencies)?;

    Ok(())
}

pub fn encode<const N: usize>(src: &[u8], ctx: &Context, dst: &mut Vec<u8>) -> io::Result<()> {
    let frequencies = &ctx.frequencies;

    let mut symbols = [Symbol::default(); ALPHABET_SIZE];
    build_symbols(frequencies, &mut symbols);

    let max_len = src.len();
    let mut buf = vec![[0; 2]; max_len];
    let mut start = max_len;

    let mut states = [LOWER_BOUND; N];

    let (chunks, remainder) = src.as_chunks::<N>();

    for (state, &sym) in states.iter_mut().zip(remainder).rev() {
        let symbol = &symbols[usize::from(sym)];
        let (s, n) = state_renormalize(*state, symbol.upper_bound(), &mut buf[start - 1]);
        *state = symbol.step(s);
        start -= n;
    }

    let (state_chunks, _) = states.as_chunks_mut::<4>();

    for chunk in chunks.iter().rev() {
        let (sym_chunks, _) = chunk.as_chunks::<4>();

        for (state_chunk, sym_chunk) in state_chunks.iter_mut().zip(sym_chunks).rev() {
            let syms = sym_chunk.map(|sym| &symbols[usize::from(sym)]);

            // SAFETY: `start >= 4`.
            let chunk_dst = buf[..start].last_chunk_mut().unwrap();
            start -= states_renormalize(state_chunk, syms.map(|s| s.upper_bound()), chunk_dst);

            for (state, sym) in state_chunk.iter_mut().zip(syms) {
                *state = sym.step(*state);
            }
        }
    }

    let data = buf[start..].as_flattened();
    dst.reserve(N * size_of::<u32>() + data.len());
    write_states(dst, &states)?;
    dst.extend(data);

    Ok(())
}

fn write_frequencies(dst: &mut Vec<u8>, frequencies: &Frequencies) -> io::Result<()> {
    for &f in frequencies {
        if f > 0 {
            write_uint7(dst, u32::from(f))?;
        }
    }

    Ok(())
}

fn build_alphabet(frequencies: &Frequencies) -> [bool; ALPHABET_SIZE] {
    frequencies.map(|f| f > 0)
}

// This follows Yann Collet's description from
// <https://fastcompression.blogspot.com/2014/09/counting-bytes-fast-little-trick-from.html>.
fn build_raw_frequencies(src: &[u8]) -> RawFrequencies {
    const STRIPE_COUNT: usize = 8;

    let mut dsts = [[0; ALPHABET_SIZE]; STRIPE_COUNT];

    let (chunks, remainder) = src.as_chunks::<STRIPE_COUNT>();

    for chunk in chunks {
        for (dst, &b) in dsts.iter_mut().zip(chunk) {
            dst[usize::from(b)] += 1;
        }
    }

    // SAFETY: `dsts` is nonempty.
    let (dst, rest) = dsts.split_first_mut().unwrap();

    for &b in remainder {
        dst[usize::from(b)] += 1;
    }

    for fs in rest {
        for (d, f) in dst.iter_mut().zip(fs) {
            *d += *f;
        }
    }

    *dst
}

pub(super) fn normalize_frequencies(raw_frequencies: &RawFrequencies) -> Frequencies {
    let mut normalized_frequencies = [0; ALPHABET_SIZE];
    normalize_frequencies_into(raw_frequencies, &mut normalized_frequencies);
    normalized_frequencies
}

pub(super) fn normalize_frequencies_into(raw_frequencies: &[u32], dst: &mut [u16]) {
    // § 3.1 "Frequency tables" (2023-03-15): "...the final power of two used in the Order-0
    // (4096)..."
    const SCALING_FACTOR: u16 = 4096;

    let (max_index, sum) = describe_frequencies(raw_frequencies);

    if sum == 0 {
        dst.fill(0);
        return;
    }

    let mut scale = (u64::from(SCALING_FACTOR) << 32).div_ceil(sum);

    loop {
        let mut normalized_sum = 0;

        for (&f, g) in raw_frequencies.iter().zip(dst.iter_mut()) {
            let normalized_frequency = ((u64::from(f) * scale) >> 32) as u16;
            // SAFETY: `normalized_frequency <= SCALING_FACTOR`.
            *g = normalized_frequency.max(u16::from(f > 0));

            normalized_sum += *g;
        }

        if normalized_sum < SCALING_FACTOR {
            dst[max_index] += SCALING_FACTOR - normalized_sum;
            break;
        } else if normalized_sum - SCALING_FACTOR > dst[max_index] / 2 {
            scale = scale * u64::from(SCALING_FACTOR) / u64::from(normalized_sum);
        } else {
            dst[max_index] -= normalized_sum - SCALING_FACTOR;
            break;
        }
    }
}

fn describe_frequencies(raw_frequencies: &[u32]) -> (usize, u64) {
    let mut max = u32::MIN;
    let mut sum = 0;

    for &f in raw_frequencies {
        max = max.max(f);
        sum += u64::from(f);
    }

    let max_index = raw_frequencies.iter().rposition(|&f| f == max).unwrap_or(0);

    (max_index, sum)
}

pub(super) fn build_symbols(frequencies: &[u16], symbols: &mut Symbols) {
    let mut cumulative_frequency = 0;

    for (sym, &f) in symbols.iter_mut().zip(frequencies) {
        if f > 0 {
            *sym = Symbol::new(f, cumulative_frequency);
            cumulative_frequency += f;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_frequencies() -> io::Result<()> {
        let src = b"abracadabra";
        let frequencies = build_raw_frequencies(src).map(|f| f as u16);

        let mut dst = Vec::new();
        write_frequencies(&mut dst, &frequencies)?;

        let expected = [
            0x05, // frequencies[b'a'] = 5
            0x02, // frequencies[b'b'] = 2
            0x01, // frequencies[b'c'] = 1
            0x01, // frequencies[b'd'] = 1
            0x02, // frequencies[b'r'] = 2
        ];

        assert_eq!(dst, expected);

        Ok(())
    }

    #[test]
    fn test_build_alphabet() {
        let src = b"abracadabra";
        let frequencies = build_raw_frequencies(src).map(|f| f as u16);

        let mut expected = [false; ALPHABET_SIZE];

        for &sym in src {
            expected[usize::from(sym)] = true;
        }

        assert_eq!(build_alphabet(&frequencies), expected);
    }

    #[test]
    fn test_build_raw_frequencies() {
        let src = b"abracadabra";

        let mut expected = [0; ALPHABET_SIZE];
        expected[usize::from(b'a')] = 5;
        expected[usize::from(b'b')] = 2;
        expected[usize::from(b'c')] = 1;
        expected[usize::from(b'd')] = 1;
        expected[usize::from(b'r')] = 2;

        assert_eq!(build_raw_frequencies(src), expected);
    }

    #[test]
    fn test_normalize_frequencies() {
        let src = b"abracadabra";
        let frequencies = build_raw_frequencies(src);

        let mut expected = [0; ALPHABET_SIZE];
        expected[usize::from(b'a')] = 1864;
        expected[usize::from(b'b')] = 744;
        expected[usize::from(b'c')] = 372;
        expected[usize::from(b'd')] = 372;
        expected[usize::from(b'r')] = 744;

        assert_eq!(normalize_frequencies(&frequencies), expected);

        let raw_frequencies = [0; ALPHABET_SIZE];
        assert_eq!(normalize_frequencies(&raw_frequencies), [0; ALPHABET_SIZE]);

        let mut raw_frequencies = [1; ALPHABET_SIZE];
        raw_frequencies[..32].fill(1024);

        let mut expected = [1; ALPHABET_SIZE];
        expected[..32].fill(121);

        assert_eq!(normalize_frequencies(&raw_frequencies), expected);
    }

    #[test]
    fn test_describe_frequencies() {
        let src = b"abracadabra";
        let frequencies = build_raw_frequencies(src);
        let (max_index, sum) = describe_frequencies(&frequencies);
        assert_eq!(max_index, usize::from(b'a'));
        assert_eq!(sum, 11);
    }
}
