use std::io::{self, Write};

use super::{
    Symbol, header, order_0, state_renormalize, states_renormalize, write_header, write_states,
};
use crate::{
    codecs::rans_4x8::{ALPHABET_SIZE, LOWER_BOUND, Order, STATE_COUNT},
    io::writer::num::write_u8,
};

const CONTEXT_SIZE: usize = 2;
const NUL: u8 = 0x00;

type Alphabet = [bool; ALPHABET_SIZE];
type RawFrequencies = Vec<[u32; ALPHABET_SIZE]>;
type Frequencies = [[u16; ALPHABET_SIZE]; ALPHABET_SIZE]; // F
type Symbols = Vec<[Symbol; ALPHABET_SIZE]>;

pub fn encode(src: &[u8]) -> io::Result<Vec<u8>> {
    // § 2.2.1 "rANS entropy encoding: Interleaving" (2023-03-15): "We do not permit Order-1
    // encoding of data streams smaller than 4 bytes."
    if src.len() < STATE_COUNT {
        return Err(io::Error::from(io::ErrorKind::InvalidInput));
    }

    let (alphabet, raw_frequencies) = build_raw_frequencies(src);
    let frequencies = normalize_frequencies(&alphabet, &raw_frequencies);
    let symbols = build_symbols(&alphabet, &frequencies);

    let mut buf = Vec::new();
    let mut states = [LOWER_BOUND; STATE_COUNT];

    let [chunk_0, chunk_1, chunk_2, chunk_3, chunk_4] = split_chunks(src);

    // § 2.2.1 "rANS entropy encoding: Interleaving" (2023-03-15): "Any remainder, when the input
    // buffer is not divisible by 4, is processed ... by the 4th rANS state."
    for syms in chunk_4.windows(CONTEXT_SIZE).rev() {
        let (i, j) = (usize::from(syms[0]), usize::from(syms[1]));
        let symbol = symbols[i][j];
        states[3] = state_renormalize(states[3], symbol.upper_bound(), &mut buf);
        states[3] = symbol.step(states[3]);
    }

    // SAFETY: Each chunk is nonempty because `src.len() >= STATE_COUNT`.
    let (s0, c0) = chunk_0.split_last().unwrap();
    let (s1, c1) = chunk_1.split_last().unwrap();
    let (s2, c2) = chunk_2.split_last().unwrap();
    let (s3, c3) = chunk_3.split_last().unwrap();

    let mut next_syms = [*s0, *s1, *s2, *s3];

    let syms_rev = c0
        .iter()
        .rev()
        .zip(c1.iter().rev())
        .zip(c2.iter().rev())
        .zip(c3.iter().rev());

    let mut len = buf.len();
    buf.resize(len + chunk_0.len() * 8, 0);

    for (((&s0, &s1), &s2), &s3) in syms_rev {
        let syms = [
            symbols[usize::from(s0)][usize::from(next_syms[0])],
            symbols[usize::from(s1)][usize::from(next_syms[1])],
            symbols[usize::from(s2)][usize::from(next_syms[2])],
            symbols[usize::from(s3)][usize::from(next_syms[3])],
        ];

        // SAFETY: `len + 8 <= buf.len()`.
        let chunk_dst = buf[len..].first_chunk_mut().unwrap();
        len += states_renormalize(&mut states, syms.map(|s| s.upper_bound()), chunk_dst);

        for (state, sym) in states.iter_mut().zip(syms) {
            *state = sym.step(*state);
        }

        next_syms = [s0, s1, s2, s3];
    }

    let syms = next_syms.map(|sym| symbols[usize::from(NUL)][usize::from(sym)]);

    // SAFETY: `len + 8 <= buf.len()`.
    let chunk_dst = buf[len..].first_chunk_mut().unwrap();
    len += states_renormalize(&mut states, syms.map(|s| s.upper_bound()), chunk_dst);

    for (state, sym) in states.iter_mut().zip(syms) {
        *state = sym.step(*state);
    }

    let mut dst = vec![0; header::SIZE];

    write_frequencies(&mut dst, &alphabet, &frequencies)?;
    write_states(&mut dst, &states)?;
    dst.extend(buf[..len].iter().rev());

    let compressed_size = dst[header::SIZE..].len();
    // SAFETY: `dst.len() >= header::SIZE`.
    let header_dst = dst.first_chunk_mut().unwrap();
    write_header(header_dst, Order::One, compressed_size, src.len())?;

    Ok(dst)
}

fn write_frequencies<W>(
    writer: &mut W,
    alphabet: &Alphabet,
    frequencies: &Frequencies,
) -> io::Result<()>
where
    W: Write,
{
    let mut iter = alphabet.iter().zip(frequencies).enumerate();
    let mut prev_sym = None;

    while let Some((sym, (&a, f))) = iter.next() {
        if !a {
            continue;
        }

        // SAFETY: `sym < ALPHABET_SIZE`.
        write_u8(writer, sym as u8)?;

        if sym > 0 && prev_sym == Some(sym - 1) {
            let i = sym + 1;

            let len = alphabet[i..]
                .iter()
                .position(|&a| !a)
                .unwrap_or(ALPHABET_SIZE - i);

            // SAFETY: `len < ALPHABET_SIZE`.
            write_u8(writer, len as u8)?;

            order_0::write_frequencies(writer, f)?;

            for (sym, (_, g)) in iter.by_ref().take(len) {
                order_0::write_frequencies(writer, g)?;
                prev_sym = Some(sym);
            }

            continue;
        }

        order_0::write_frequencies(writer, f)?;

        prev_sym = Some(sym);
    }

    write_u8(writer, NUL)?;

    Ok(())
}

fn build_raw_frequencies(src: &[u8]) -> (Alphabet, RawFrequencies) {
    let mut alphabet = [false; ALPHABET_SIZE];
    let mut frequencies = vec![[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    // § 2.1.2 "Frequency table: Order-1 encoding": "We use the ASCII value (`\0`) as the starting
    // context for each interleaved rANS state..."
    let chunk_size = src.len() / STATE_COUNT;

    for chunk in src.chunks_exact(chunk_size).take(STATE_COUNT) {
        // SAFETY: `chunk.len() > 0`.
        let (i, j) = (usize::from(NUL), usize::from(chunk[0]));
        alphabet[i] = true;
        frequencies[i][j] += 1;
    }

    for syms in src.windows(CONTEXT_SIZE) {
        let (i, j) = (usize::from(syms[0]), usize::from(syms[1]));
        alphabet[i] = true;
        frequencies[i][j] += 1;
    }

    (alphabet, frequencies)
}

fn normalize_frequencies(alphabet: &Alphabet, raw_frequencies: &RawFrequencies) -> Frequencies {
    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for ((has_context, f), g) in alphabet.iter().zip(raw_frequencies).zip(&mut frequencies) {
        if *has_context {
            *g = order_0::normalize_frequencies(f);
        }
    }

    frequencies
}

fn build_symbols(alphabet: &Alphabet, frequencies: &Frequencies) -> Symbols {
    let mut symbols = vec![[Symbol::default(); ALPHABET_SIZE]; ALPHABET_SIZE];

    for ((has_context, f), symbol) in alphabet.iter().zip(frequencies).zip(&mut symbols) {
        if *has_context {
            *symbol = order_0::build_symbols(f);
        }
    }

    symbols
}

fn split_chunks(buf: &[u8]) -> [&[u8]; 5] {
    let chunk_size = buf.len() / STATE_COUNT;

    let (left_chunk, right_chunk) = buf.split_at(2 * chunk_size);
    let (chunk_0, chunk_1) = left_chunk.split_at(chunk_size);
    let (chunk_2, chunk_3_4) = right_chunk.split_at(chunk_size);
    let (chunk_3, _) = chunk_3_4.split_at(chunk_size);

    // The last chunk includes the last byte of chunk 3 for context.
    let chunk_4 = &chunk_3_4[chunk_size - 1..];

    [chunk_0, chunk_1, chunk_2, chunk_3, chunk_4]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_frequencies() -> io::Result<()> {
        // § 2.1.2 "Frequency table: Order-1 encoding" (563e8ab 2025-04-07):
        // "abracadabraabracadabraabracadabraabracadabrad".
        let mut alphabet = [false; ALPHABET_SIZE];
        alphabet[usize::from(NUL)] = true;
        alphabet[usize::from(b'a')] = true;
        alphabet[usize::from(b'b')] = true;
        alphabet[usize::from(b'c')] = true;
        alphabet[usize::from(b'd')] = true;
        alphabet[usize::from(b'r')] = true;

        let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        frequencies[usize::from(NUL)][usize::from(b'a')] = 4;
        frequencies[usize::from(b'a')][usize::from(b'a')] = 3;
        frequencies[usize::from(b'a')][usize::from(b'b')] = 8;
        frequencies[usize::from(b'a')][usize::from(b'c')] = 4;
        frequencies[usize::from(b'a')][usize::from(b'd')] = 5;
        frequencies[usize::from(b'b')][usize::from(b'r')] = 8;
        frequencies[usize::from(b'c')][usize::from(b'a')] = 4;
        frequencies[usize::from(b'd')][usize::from(b'a')] = 4;
        frequencies[usize::from(b'r')][usize::from(b'a')] = 8;

        let mut dst = Vec::new();
        write_frequencies(&mut dst, &alphabet, &frequencies)?;

        let expected = [
            0x00, // symbols[0] = '\0' {
            b'a', //   symbols[1] = 'a'
            0x04, //     frequencies['\0']['a'] = 4
            0x00, // }
            b'a', // symbols[0] = 'a' {
            b'a', //   symbols[1] = 'a'
            0x03, //     frequencies['a']['a'] = 3
            b'b', //   symbols[1] = 'b'
            0x02, //     run length = 2
            0x08, //     frequencies['a']['b'] = 8
            0x04, //     frequencies['a']['c'] = 4
            0x05, //     frequencies['a']['d'] = 5
            0x00, // }
            b'b', // symbols[0] = 'b' {
            0x02, //   run length = 2
            b'r', //   symbols[1] = 'r'
            0x08, //     frequencies['b']['r'] = 8
            0x00, // }
            //    // symbols[0] = 'c' {
            b'a', //   symbols[1] = 'a'
            0x04, //     frequencies['c']['a'] = 4
            0x00, // }
            //    // symbols[0] = 'd' {
            b'a', //   symbols[1] = 'a'
            0x04, //     frequencies['d']['a'] = 4
            0x00, // }
            b'r', // symbols[0] = 'r' {
            b'a', //   symbols[1] = 'a'
            0x08, //     frequencies['r']['a'] = 8
            0x00, // }
            0x00, // EOF
        ];

        assert_eq!(dst, expected);

        Ok(())
    }

    #[test]
    fn test_build_raw_frequencies() {
        // § 2.1.2 "Frequency table: Order-1 encoding" (563e8ab 2025-04-07)
        let src = b"abracadabraabracadabraabracadabraabracadabrad";

        let mut expected_alphabet = [false; ALPHABET_SIZE];
        expected_alphabet[usize::from(NUL)] = true;
        expected_alphabet[usize::from(b'a')] = true;
        expected_alphabet[usize::from(b'b')] = true;
        expected_alphabet[usize::from(b'c')] = true;
        expected_alphabet[usize::from(b'd')] = true;
        expected_alphabet[usize::from(b'r')] = true;

        let mut expected_frequencies = vec![[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        expected_frequencies[usize::from(NUL)][usize::from(b'a')] = 4;
        expected_frequencies[usize::from(b'a')][usize::from(b'a')] = 3;
        expected_frequencies[usize::from(b'a')][usize::from(b'b')] = 8;
        expected_frequencies[usize::from(b'a')][usize::from(b'c')] = 4;
        expected_frequencies[usize::from(b'a')][usize::from(b'd')] = 5;
        expected_frequencies[usize::from(b'b')][usize::from(b'r')] = 8;
        expected_frequencies[usize::from(b'c')][usize::from(b'a')] = 4;
        expected_frequencies[usize::from(b'd')][usize::from(b'a')] = 4;
        expected_frequencies[usize::from(b'r')][usize::from(b'a')] = 8;

        assert_eq!(
            build_raw_frequencies(src),
            (expected_alphabet, expected_frequencies)
        );

        let src = b"noodles";

        let mut expected_alphabet = [false; ALPHABET_SIZE];
        expected_alphabet[usize::from(NUL)] = true;
        expected_alphabet[usize::from(b'n')] = true;
        expected_alphabet[usize::from(b'o')] = true;
        expected_alphabet[usize::from(b'd')] = true;
        expected_alphabet[usize::from(b'l')] = true;
        expected_alphabet[usize::from(b'e')] = true;

        let mut expected_frequencies = vec![[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        expected_frequencies[usize::from(NUL)][usize::from(b'd')] = 1;
        expected_frequencies[usize::from(NUL)][usize::from(b'n')] = 1;
        expected_frequencies[usize::from(NUL)][usize::from(b'o')] = 2;
        expected_frequencies[usize::from(b'd')][usize::from(b'l')] = 1;
        expected_frequencies[usize::from(b'e')][usize::from(b's')] = 1;
        expected_frequencies[usize::from(b'l')][usize::from(b'e')] = 1;
        expected_frequencies[usize::from(b'n')][usize::from(b'o')] = 1;
        expected_frequencies[usize::from(b'o')][usize::from(b'd')] = 1;
        expected_frequencies[usize::from(b'o')][usize::from(b'o')] = 1;

        assert_eq!(
            build_raw_frequencies(src),
            (expected_alphabet, expected_frequencies)
        );
    }

    #[test]
    fn test_normalize_frequencies() {
        // § 2.1.2 "Frequency table: Order-1 encoding" (563e8ab 2025-04-07)
        let src = b"abracadabraabracadabraabracadabraabracadabrad";
        let (alphabet, raw_frequencies) = build_raw_frequencies(src);

        let mut expected = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        expected[usize::from(NUL)][usize::from(b'a')] = 4095;
        expected[usize::from(b'a')][usize::from(b'a')] = 614;
        expected[usize::from(b'a')][usize::from(b'b')] = 1639;
        expected[usize::from(b'a')][usize::from(b'c')] = 819;
        expected[usize::from(b'a')][usize::from(b'd')] = 1023;
        expected[usize::from(b'b')][usize::from(b'r')] = 4095;
        expected[usize::from(b'c')][usize::from(b'a')] = 4095;
        expected[usize::from(b'd')][usize::from(b'a')] = 4095;
        expected[usize::from(b'r')][usize::from(b'a')] = 4095;

        assert_eq!(normalize_frequencies(&alphabet, &raw_frequencies), expected);
    }

    #[test]
    fn test_split_chunks() {
        assert_eq!(
            split_chunks(&[1, 2, 3, 4]),
            [&[1][..], &[2][..], &[3][..], &[4][..], &[4][..]]
        );

        assert_eq!(
            split_chunks(&[1, 2, 3, 4, 5]),
            [&[1][..], &[2][..], &[3][..], &[4][..], &[4, 5][..]]
        );

        // § 2.1.2 "Frequency table: Order-1 encoding" (563e8ab 2025-04-07)
        assert_eq!(
            split_chunks(b"abracadabraabracadabraabracadabraabracadabrad"),
            [
                &b"abracadabra"[..],
                &b"abracadabra"[..],
                &b"abracadabra"[..],
                &b"abracadabra"[..],
                &b"ad"[..],
            ]
        );
    }
}
