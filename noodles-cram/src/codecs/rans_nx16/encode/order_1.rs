use std::{array, io};

use super::{Symbol, order_0, state_renormalize, states_renormalize, write_alphabet, write_states};
use crate::{
    codecs::rans_nx16::{ALPHABET_SIZE, LOWER_BOUND},
    io::writer::num::{write_u8, write_uint7},
};

const CONTEXT_SIZE: usize = 2;
const NUL: u8 = 0x00;

type RawFrequencies = [[u32; ALPHABET_SIZE]; ALPHABET_SIZE];
type Frequencies = [[u16; ALPHABET_SIZE]; ALPHABET_SIZE];
type Symbols = Box<[[Symbol; ALPHABET_SIZE]; ALPHABET_SIZE]>;

pub(super) struct Context {
    alphabet: [bool; ALPHABET_SIZE],
    frequencies: Frequencies,
}

pub(super) fn build_context<const N: usize>(src: &[u8]) -> Context {
    let alphabet = build_alphabet(src);
    let frequencies = build_frequencies::<N>(src);
    let normalized_frequencies = normalize_frequencies(&alphabet, &frequencies);

    Context {
        alphabet,
        frequencies: normalized_frequencies,
    }
}

pub(super) fn write_context(dst: &mut Vec<u8>, ctx: &Context) -> io::Result<()> {
    // bits = 12, no compression (0)
    write_u8(dst, 12 << 4)?;
    write_alphabet(dst, &ctx.alphabet)?;
    write_frequencies(dst, &ctx.alphabet, &ctx.frequencies)?;
    Ok(())
}

pub fn encode<const N: usize>(src: &[u8], ctx: &Context, dst: &mut Vec<u8>) -> io::Result<()> {
    let frequencies = &ctx.frequencies;
    let symbols = build_symbols(&ctx.alphabet, frequencies);

    let max_len = src.len();
    let mut buf = vec![[0; 2]; max_len];
    let mut start = max_len;

    let mut states = [LOWER_BOUND; N];

    let (chunks, remainder) = split_chunks::<N>(src);

    if !remainder.is_empty() {
        let state = states.last_mut().unwrap();

        for syms in remainder.windows(CONTEXT_SIZE).rev() {
            let (i, j) = (usize::from(syms[0]), usize::from(syms[1]));
            let symbol = &symbols[i][j];
            let (s, n) = state_renormalize(*state, symbol.upper_bound(), &mut buf[start - 1]);
            *state = symbol.step(s);
            start -= n;
        }
    }

    let chunk_size = src.len() / N;

    // SAFETY: Each chunk is nonempty because `src.len() >= N`.
    let n = chunk_size - 1;
    let mut next_syms = chunks.map(|chunk| usize::from(chunk[n]));
    let chunks = chunks.map(|chunk| &chunk[..n]);

    let (state_chunks, _) = states.as_chunks_mut::<4>();
    let (src_chunks, _) = chunks.as_chunks::<4>();
    let (next_sym_chunks, _) = next_syms.as_chunks_mut::<4>();

    for i in (0..n).rev() {
        for ((state_chunk, src_chunk), next_sym_chunk) in state_chunks
            .iter_mut()
            .zip(src_chunks)
            .zip(next_sym_chunks.iter_mut())
            .rev()
        {
            let curr_syms = src_chunk.map(|chunk| usize::from(chunk[i]));

            let syms = [
                &symbols[curr_syms[0]][next_sym_chunk[0]],
                &symbols[curr_syms[1]][next_sym_chunk[1]],
                &symbols[curr_syms[2]][next_sym_chunk[2]],
                &symbols[curr_syms[3]][next_sym_chunk[3]],
            ];

            // SAFETY: `start >= 4`.
            let chunk_dst = buf[..start].last_chunk_mut().unwrap();
            start -= states_renormalize(state_chunk, syms.map(|s| s.upper_bound()), chunk_dst);

            for (state, sym) in state_chunk.iter_mut().zip(syms) {
                *state = sym.step(*state);
            }

            *next_sym_chunk = curr_syms;
        }
    }

    for (state_chunk, next_sym_chunk) in state_chunks.iter_mut().zip(next_sym_chunks.iter()).rev() {
        let syms = next_sym_chunk.map(|sym| &symbols[usize::from(NUL)][sym]);

        // SAFETY: `start >= 4`.
        let chunk_dst = buf[..start].last_chunk_mut().unwrap();
        start -= states_renormalize(state_chunk, syms.map(|s| s.upper_bound()), chunk_dst);

        for (state, sym) in state_chunk.iter_mut().zip(syms) {
            *state = sym.step(*state);
        }
    }

    let data = buf[start..].as_flattened();
    dst.reserve(N * size_of::<u32>() + data.len());
    write_states(dst, &states)?;
    dst.extend(data);

    Ok(())
}

fn write_frequencies(
    dst: &mut Vec<u8>,
    alphabet: &[bool; ALPHABET_SIZE],
    frequencies: &Frequencies,
) -> io::Result<()> {
    for (_, fs) in alphabet.iter().zip(frequencies).filter(|(a, _)| **a) {
        let mut iter = alphabet.iter().zip(fs).filter(|(b, _)| **b).peekable();

        while let Some((_, &f)) = iter.next() {
            write_uint7(dst, u32::from(f))?;

            if f == 0 {
                let mut len = 0;

                while let Some((_, g)) = iter.peek()
                    && **g == 0
                {
                    len += 1;
                    iter.next();
                }

                let n = u8::try_from(len)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
                write_u8(dst, n)?;
            }
        }
    }

    Ok(())
}

fn build_alphabet(src: &[u8]) -> [bool; ALPHABET_SIZE] {
    let mut alphabet = [false; ALPHABET_SIZE];
    alphabet[usize::from(NUL)] = true;

    for &b in src {
        let i = usize::from(b);
        alphabet[i] = true;
    }

    alphabet
}

fn build_frequencies<const N: usize>(src: &[u8]) -> RawFrequencies {
    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    let chunk_size = src.len() / N;

    for chunk in src.chunks_exact(chunk_size).take(N) {
        let (i, j) = (usize::from(NUL), usize::from(chunk[0]));
        frequencies[i][j] += 1;
    }

    for syms in src.windows(CONTEXT_SIZE) {
        let (i, j) = (usize::from(syms[0]), usize::from(syms[1]));
        frequencies[i][j] += 1;
    }

    frequencies
}

fn normalize_frequencies(
    alphabet: &[bool; ALPHABET_SIZE],
    raw_frequencies: &RawFrequencies,
) -> Frequencies {
    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for ((&a, f), g) in alphabet.iter().zip(raw_frequencies).zip(&mut frequencies) {
        if a {
            *g = order_0::normalize_frequencies(f);
        }
    }

    frequencies
}

fn build_symbols(alphabet: &[bool; ALPHABET_SIZE], frequencies: &Frequencies) -> Symbols {
    let mut symbols: Symbols = vec![[Symbol::default(); ALPHABET_SIZE]; ALPHABET_SIZE]
        .into_boxed_slice()
        .try_into()
        .ok()
        .unwrap();

    for ((&a, f), s) in alphabet.iter().zip(frequencies).zip(symbols.iter_mut()) {
        if a {
            order_0::build_symbols(f, s);
        }
    }

    symbols
}

fn split_chunks<const N: usize>(src: &[u8]) -> ([&[u8]; N], &[u8]) {
    let (q, r) = (src.len() / N, src.len() % N);
    let i = q * N;

    // SAFETY: `i` <= `src.len()`.
    let mut buf = &src[..i];

    let chunks = array::from_fn(|_| buf.split_off(..q).unwrap());
    let remainder = if r > 0 { &src[i - 1..] } else { &[] };

    (chunks, remainder)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_frequencies() -> io::Result<()> {
        let src = b"abra";
        let frequencies = build_frequencies::<4>(src).map(|fs| fs.map(|f| f as u16));
        let alphabet = build_alphabet(src);

        let mut dst = Vec::new();
        write_frequencies(&mut dst, &alphabet, &frequencies)?;

        let expected = [
            0x00, // frequencies[NUL][NUL] = 0
            0x00, // run length = 0
            0x02, // frequencies[NUL]['a'] = 2
            0x01, // frequencies[NUL]['b'] = 1
            0x01, // frequencies[NUL]['r'] = 1
            0x00, // frequencies['a'][NUL] = 0
            0x01, // run length = 1
            0x01, // frequencies['a']['b'] = 1
            0x00, // frequencies['a']['r'] = 0
            0x00, // run length = 0
            0x00, // frequencies['b'][NUL] = 0
            0x02, // run length = 2
            0x01, // frequencies['b']['r'] = 1
            0x00, // frequencies['r'][NUL] = 0
            0x00, // run length = 0
            0x01, // frequencies['r']['a'] = 1
            0x00, // frequencies['r']['b'] = 0
            0x01, // run length = 1
        ];

        assert_eq!(dst, expected);

        Ok(())
    }

    #[test]
    fn test_build_alphabet() {
        let src = b"abracadabra";

        let mut expected = [false; ALPHABET_SIZE];
        expected[usize::from(NUL)] = true;
        expected[usize::from(b'a')] = true;
        expected[usize::from(b'b')] = true;
        expected[usize::from(b'c')] = true;
        expected[usize::from(b'd')] = true;
        expected[usize::from(b'r')] = true;

        assert_eq!(build_alphabet(src), expected);
    }

    #[test]
    fn test_build_frequencies() {
        let src = b"abracadabra";

        let mut expected = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        expected[usize::from(NUL)][usize::from(b'a')] = 1;
        expected[usize::from(NUL)][usize::from(b'c')] = 1;
        expected[usize::from(NUL)][usize::from(b'd')] = 1;
        expected[usize::from(NUL)][usize::from(b'r')] = 1;
        expected[usize::from(b'a')][usize::from(b'b')] = 2;
        expected[usize::from(b'a')][usize::from(b'c')] = 1;
        expected[usize::from(b'a')][usize::from(b'd')] = 1;
        expected[usize::from(b'b')][usize::from(b'r')] = 2;
        expected[usize::from(b'c')][usize::from(b'a')] = 1;
        expected[usize::from(b'd')][usize::from(b'a')] = 1;
        expected[usize::from(b'r')][usize::from(b'a')] = 2;

        assert_eq!(build_frequencies::<4>(src), expected);
    }

    #[test]
    fn test_split_chunks() {
        assert_eq!(
            split_chunks::<4>(b"abracadabra"),
            (
                [&b"ab"[..], &b"ra"[..], &b"ca"[..], &b"da"[..]],
                &b"abra"[..]
            )
        );

        assert_eq!(
            split_chunks::<2>(b"ndls"),
            ([&b"nd"[..], &b"ls"[..]], &[][..])
        );
    }
}
