use std::io;

use super::{EncodingSymbol, LOWER_BOUND, ReverseWriter, order_0, write_alphabet, write_states};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::writer::num::{write_u8, write_uint7},
};

const CONTEXT_SIZE: usize = 2;
const NORMALIZATION_BITS: u32 = 12;
const NUL: u8 = 0x00;

type Frequencies = [[u32; ALPHABET_SIZE]; ALPHABET_SIZE];

pub(super) struct Context {
    alphabet: [bool; ALPHABET_SIZE],
    frequencies: Frequencies,
}

pub(super) fn build_context(src: &[u8], state_count: usize) -> Context {
    let alphabet = build_alphabet(src);
    let frequencies = build_frequencies(src, state_count);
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

pub fn encode(src: &[u8], ctx: &Context, state_count: usize, dst: &mut Vec<u8>) -> io::Result<()> {
    let frequencies = &ctx.frequencies;
    let cumulative_frequencies = build_cumulative_frequencies(&ctx.alphabet, frequencies);

    // Only contexts in the alphabet occur, so only they get a row of steps. The others share an
    // empty row. This is taken from pasta (https://github.com/DylanCosto/pasta).
    let mut symbols = Vec::new();

    for i in contexts(&ctx.alphabet) {
        let mut row = [EncodingSymbol::default(); ALPHABET_SIZE];
        let (fs, gs) = (&frequencies[i], &cumulative_frequencies[i]);

        for ((symbol, &f), &g) in row.iter_mut().zip(fs).zip(gs) {
            if f > 0 {
                *symbol = EncodingSymbol::new(f, g, NORMALIZATION_BITS);
            }
        }

        symbols.push(row);
    }

    let empty_row = [EncodingSymbol::default(); ALPHABET_SIZE];
    let mut rows = [&empty_row; ALPHABET_SIZE];

    for (i, row) in contexts(&ctx.alphabet).zip(&symbols) {
        rows[i] = row;
    }

    let put = |state: &mut u32, i: u8, j: u8, buf: &mut ReverseWriter| {
        *state = rows[usize::from(i)][usize::from(j)].put(*state, buf);
    };

    let mut buf = ReverseWriter::for_symbols(src.len());
    let mut states = vec![LOWER_BOUND; state_count];

    let (chunks, remainder) = split_chunks(src, state_count);

    if !remainder.is_empty() {
        let state = states.last_mut().unwrap();

        for syms in remainder.windows(CONTEXT_SIZE).rev() {
            put(state, syms[0], syms[1], &mut buf);
        }
    }

    let chunk_size = src.len() / state_count;

    for i in (1..chunk_size).rev() {
        for (state, chunk) in states.iter_mut().rev().zip(chunks.iter().rev()) {
            put(state, chunk[i - 1], chunk[i], &mut buf);
        }
    }

    for (state, chunk) in states.iter_mut().rev().zip(chunks.iter().rev()) {
        put(state, NUL, chunk[0], &mut buf);
    }

    write_states(dst, &states)?;
    dst.extend(buf.as_slice());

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
            write_uint7(dst, f)?;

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

fn build_frequencies(src: &[u8], state_count: usize) -> Frequencies {
    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    let chunk_size = src.len() / state_count;

    for chunk in src.chunks_exact(chunk_size).take(state_count) {
        let (i, j) = (usize::from(NUL), usize::from(chunk[0]));
        frequencies[i][j] += 1;
    }

    add_pair_frequencies(src, &mut frequencies);

    frequencies
}

/// Adds the count of each pair of adjacent symbols in `src`.
///
/// As in order 0, long inputs are counted into four tables in turn and added up. Below
/// `MIN_SPLIT_LEN`, the other tables cost more than they save. This is taken from pasta
/// (https://github.com/DylanCosto/pasta).
fn add_pair_frequencies(src: &[u8], frequencies: &mut Frequencies) {
    const MIN_SPLIT_LEN: usize = 500_000;

    let Some((&first, rest)) = src.split_first() else {
        return;
    };

    let mut prev_sym = first;

    if src.len() < MIN_SPLIT_LEN {
        for &sym in rest {
            frequencies[usize::from(prev_sym)][usize::from(sym)] += 1;
            prev_sym = sym;
        }

        return;
    }

    let mut tables = vec![[[0; ALPHABET_SIZE]; ALPHABET_SIZE]; 3];
    let [t1, t2, t3] = &mut tables[..] else {
        unreachable!();
    };

    let (chunks, remainder) = rest.as_chunks::<4>();

    for &[a, b, c, d] in chunks {
        frequencies[usize::from(prev_sym)][usize::from(a)] += 1;
        t1[usize::from(a)][usize::from(b)] += 1;
        t2[usize::from(b)][usize::from(c)] += 1;
        t3[usize::from(c)][usize::from(d)] += 1;
        prev_sym = d;
    }

    for &sym in remainder {
        frequencies[usize::from(prev_sym)][usize::from(sym)] += 1;
        prev_sym = sym;
    }

    for table in &tables {
        for (row, other_row) in frequencies.iter_mut().zip(table) {
            for (f, g) in row.iter_mut().zip(other_row) {
                *f += g;
            }
        }
    }
}

/// Returns the contexts that can occur: the symbols in `alphabet`, which includes NUL.
fn contexts(alphabet: &[bool; ALPHABET_SIZE]) -> impl Iterator<Item = usize> + '_ {
    alphabet
        .iter()
        .enumerate()
        .filter(|(_, a)| **a)
        .map(|(i, _)| i)
}

// Rows of contexts not in the alphabet are all zero and stay so.

fn normalize_frequencies(
    alphabet: &[bool; ALPHABET_SIZE],
    raw_frequencies: &[[u32; ALPHABET_SIZE]; ALPHABET_SIZE],
) -> Frequencies {
    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for i in contexts(alphabet) {
        frequencies[i] = order_0::normalize_frequencies(&raw_frequencies[i]);
    }

    frequencies
}

fn build_cumulative_frequencies(
    alphabet: &[bool; ALPHABET_SIZE],
    frequencies: &Frequencies,
) -> [[u32; ALPHABET_SIZE]; ALPHABET_SIZE] {
    let mut cumulative_frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for i in contexts(alphabet) {
        cumulative_frequencies[i] = order_0::build_cumulative_frequencies(&frequencies[i]);
    }

    cumulative_frequencies
}

fn split_chunks(src: &[u8], state_count: usize) -> (Vec<&[u8]>, &[u8]) {
    let (q, r) = (src.len() / state_count, src.len() % state_count);
    let i = q * state_count;

    // SAFETY: `i` <= `src.len()`.
    let chunks = src[..i].chunks(q).collect();
    let remainder = if r > 0 { &src[i - 1..] } else { &[] };

    (chunks, remainder)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_frequencies() -> io::Result<()> {
        let src = b"abra";
        let frequencies = build_frequencies(src, 4);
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

        assert_eq!(build_frequencies(src, 4), expected);
    }

    #[test]
    fn test_add_pair_frequencies() {
        // Lengths around the split threshold and its remainder.
        for len in [
            0, 1, 2, 3, 499_999, 500_000, 500_001, 500_002, 500_003, 500_004,
        ] {
            let src: Vec<u8> = (0..len).map(|i| b"FFFF:FF,F"[(i * 7 / 3) % 9]).collect();

            let mut expected = vec![[0; ALPHABET_SIZE]; ALPHABET_SIZE];

            for syms in src.windows(CONTEXT_SIZE) {
                expected[usize::from(syms[0])][usize::from(syms[1])] += 1;
            }

            let mut actual = Box::new([[0; ALPHABET_SIZE]; ALPHABET_SIZE]);
            add_pair_frequencies(&src, &mut actual);

            assert!(actual[..] == expected[..], "len = {len}");
        }
    }

    #[test]
    fn test_split_chunks() {
        assert_eq!(
            split_chunks(b"abracadabra", 4),
            (
                vec![&b"ab"[..], &b"ra"[..], &b"ca"[..], &b"da"[..]],
                &b"abra"[..]
            )
        );

        assert_eq!(
            split_chunks(b"ndls", 2),
            (vec![&b"nd"[..], &b"ls"[..]], &[][..])
        );
    }
}
