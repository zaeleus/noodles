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
type RawFrequencies = Box<[[u32; ALPHABET_SIZE]; ALPHABET_SIZE]>;
type Symbols = Box<[[Symbol; ALPHABET_SIZE]; ALPHABET_SIZE]>;

pub(super) struct Tables {
    alphabet: Alphabet,
    raw_frequencies: RawFrequencies,
    frequencies_buf: RawFrequencies,
    symbols: Symbols,
}

impl Tables {
    pub(super) fn new() -> Self {
        Self {
            alphabet: [false; ALPHABET_SIZE],
            raw_frequencies: vec![[0; ALPHABET_SIZE]; ALPHABET_SIZE]
                .into_boxed_slice()
                .try_into()
                .unwrap(),
            frequencies_buf: vec![[0; ALPHABET_SIZE]; ALPHABET_SIZE]
                .into_boxed_slice()
                .try_into()
                .unwrap(),
            symbols: vec![[Symbol::default(); ALPHABET_SIZE]; ALPHABET_SIZE]
                .into_boxed_slice()
                .try_into()
                .ok()
                .unwrap(),
        }
    }

    fn clear(&mut self) {
        // Use `IntoIterator for &mut Box<[T; N]>` when MSRV >= 1.99.0.
        for (a, f) in self
            .alphabet
            .iter_mut()
            .zip(self.raw_frequencies.iter_mut())
        {
            if *a {
                f.fill(0);
                *a = false;
            }
        }
    }
}

pub fn encode(
    src: &[u8],
    tables: &mut Tables,
    buf: &mut Vec<u8>,
    dst: &mut Vec<u8>,
) -> io::Result<()> {
    // § 2.2.1 "rANS entropy encoding: Interleaving" (2023-03-15): "We do not permit Order-1
    // encoding of data streams smaller than 4 bytes."
    if src.len() < STATE_COUNT {
        return Err(io::Error::from(io::ErrorKind::InvalidInput));
    }

    tables.clear();

    let Tables {
        alphabet,
        raw_frequencies,
        symbols,
        ..
    } = tables;

    build_raw_frequencies(src, alphabet, &mut tables.frequencies_buf, raw_frequencies);

    dst.clear();
    dst.resize(header::SIZE, 0);

    write_frequencies(dst, &tables.alphabet, &tables.raw_frequencies, symbols)?;

    let [chunk_0, chunk_1, chunk_2, chunk_3, chunk_4] = split_chunks(src);

    let max_len = (chunk_0.len() + 1) * 8;

    if buf.len() < max_len {
        buf.resize(max_len, 0);
    }

    let mut len = 0;
    let mut states = [LOWER_BOUND; STATE_COUNT];

    // § 2.2.1 "rANS entropy encoding: Interleaving" (2023-03-15): "Any remainder, when the input
    // buffer is not divisible by 4, is processed ... by the 4th rANS state."
    for syms in chunk_4.windows(CONTEXT_SIZE).rev() {
        let (i, j) = (usize::from(syms[0]), usize::from(syms[1]));
        let symbol = &symbols[i][j];
        let (state, n) = state_renormalize(states[3], symbol.upper_bound(), &mut buf[len..]);
        states[3] = symbol.step(state);
        len += n;
    }

    let chunks = [chunk_0, chunk_1, chunk_2, chunk_3];

    // SAFETY: Each chunk is nonempty because `src.len() >= STATE_COUNT`.
    let n = chunk_0.len() - 1;
    let mut next_syms = chunks.map(|chunk| usize::from(chunk[n]));

    for i in (0..n).rev() {
        let curr_syms = chunks.map(|chunk| usize::from(chunk[i]));

        let syms = [
            &symbols[curr_syms[0]][next_syms[0]],
            &symbols[curr_syms[1]][next_syms[1]],
            &symbols[curr_syms[2]][next_syms[2]],
            &symbols[curr_syms[3]][next_syms[3]],
        ];

        // SAFETY: `len + 8 <= buf.len()`.
        let chunk_dst = buf[len..].first_chunk_mut().unwrap();
        len += states_renormalize(&mut states, syms.map(|s| s.upper_bound()), chunk_dst);

        for (state, sym) in states.iter_mut().zip(syms) {
            *state = sym.step(*state);
        }

        next_syms = curr_syms;
    }

    let syms = next_syms.map(|sym| &symbols[usize::from(NUL)][sym]);

    // SAFETY: `len + 8 <= buf.len()`.
    let chunk_dst = buf[len..].first_chunk_mut().unwrap();
    len += states_renormalize(&mut states, syms.map(|s| s.upper_bound()), chunk_dst);

    for (state, sym) in states.iter_mut().zip(syms) {
        *state = sym.step(*state);
    }

    write_states(dst, &states)?;
    dst.extend(buf[..len].iter().rev());

    let compressed_size = dst[header::SIZE..].len();
    // SAFETY: `dst.len() >= header::SIZE`.
    let header_dst = dst.first_chunk_mut().unwrap();
    write_header(header_dst, Order::One, compressed_size, src.len())?;

    Ok(())
}

fn write_frequencies<W>(
    writer: &mut W,
    alphabet: &Alphabet,
    raw_frequencies: &RawFrequencies,
    symbols: &mut Symbols,
) -> io::Result<()>
where
    W: Write,
{
    // Use `IntoIterator for &Box<[T; N]>` when MSRV >= 1.99.0.
    let mut iter = alphabet.iter().zip(raw_frequencies.iter()).enumerate();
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

            write_context_frequencies(writer, f, &mut symbols[sym])?;

            for (sym, (_, g)) in iter.by_ref().take(len) {
                write_context_frequencies(writer, g, &mut symbols[sym])?;
                prev_sym = Some(sym);
            }

            continue;
        }

        write_context_frequencies(writer, f, &mut symbols[sym])?;

        prev_sym = Some(sym);
    }

    write_u8(writer, NUL)?;

    Ok(())
}

fn write_context_frequencies<W>(
    writer: &mut W,
    raw_frequencies: &[u32; ALPHABET_SIZE],
    symbols: &mut [Symbol; ALPHABET_SIZE],
) -> io::Result<()>
where
    W: Write,
{
    let frequencies = order_0::normalize_frequencies(raw_frequencies);
    order_0::write_frequencies(writer, &frequencies)?;
    order_0::build_symbols(&frequencies, symbols);
    Ok(())
}

fn build_raw_frequencies(
    src: &[u8],
    alphabet: &mut Alphabet,
    frequencies_buf: &mut RawFrequencies,
    frequencies: &mut RawFrequencies,
) {
    const STRIPE_COUNT: usize = 2;

    alphabet[usize::from(NUL)] = true;

    // § 2.1.2 "Frequency table: Order-1 encoding": "We use the ASCII value (`\0`) as the starting
    // context for each interleaved rANS state..."
    let chunk_size = src.len() / STATE_COUNT;

    for k in 0..STATE_COUNT {
        let i = usize::from(NUL);
        let j = usize::from(src[k * chunk_size]);
        frequencies[i][j] += 1;
    }

    if let Some((&b0, rest)) = src.split_first() {
        let mut i = usize::from(b0);
        let (pairs, remainder) = rest.as_chunks::<STRIPE_COUNT>();

        for &[b1, b2] in pairs {
            let (j, k) = (usize::from(b1), usize::from(b2));

            alphabet[i] = true;
            alphabet[j] = true;

            frequencies[i][j] += 1;
            frequencies_buf[j][k] += 1;

            i = k;
        }

        if let &[b] = remainder {
            alphabet[i] = true;
            frequencies[i][usize::from(b)] += 1;
        }

        // Use `IntoIterator for &mut Box<[T; N]>` when MSRV >= 1.99.0.
        for ((&a, f), g) in alphabet
            .iter()
            .zip(frequencies.iter_mut())
            .zip(frequencies_buf.iter_mut())
        {
            if a {
                for (d, s) in f.iter_mut().zip(g) {
                    *d += *s;
                    *s = 0;
                }
            }
        }
    }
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
        // § 2.1.2 "Frequency table: Order-1 encoding" (563e8ab 2025-04-07)
        let src = b"abracadabraabracadabraabracadabraabracadabrad";

        let mut tables = Tables::new();

        build_raw_frequencies(
            src,
            &mut tables.alphabet,
            &mut tables.frequencies_buf,
            &mut tables.raw_frequencies,
        );

        let mut dst = Vec::new();

        write_frequencies(
            &mut dst,
            &tables.alphabet,
            &tables.raw_frequencies,
            &mut tables.symbols,
        )?;

        let expected = [
            0x00, // symbols[0] = '\0' {
            b'a', // symbols[1] = 'a'
            0x8f, 0xff, // frequencies['\0']['a'] = 4095
            0x00, // }
            b'a', // symbols[0] = 'a' {
            b'a', // symbols[1] = 'a'
            0x82, 0x66, // frequencies['a']['a'] = 614
            b'b', // symbols[1] = 'b'
            0x02, // run length = 2
            0x86, 0x67, // frequencies['a']['b'] = 1639
            0x83, 0x33, // frequencies['a']['c'] = 819
            0x83, 0xff, // frequencies['a']['d'] = 1023
            0x00, // }
            b'b', // symbols[0] = 'b' {
            0x02, // run length = 2
            b'r', // symbols[1] = 'r'
            0x8f, 0xff, // frequencies['b']['r'] = 4095
            0x00, // }
            //    // symbols[0] = 'c' {
            b'a', // symbols[1] = 'a'
            0x8f, 0xff, // frequencies['c']['a'] = 4095
            0x00, // }
            //    // symbols[0] = 'd' {
            b'a', // symbols[1] = 'a'
            0x8f, 0xff, // frequencies['d']['a'] = 4095
            0x00, // }
            b'r', // symbols[0] = 'r' {
            b'a', // symbols[1] = 'a'
            0x8f, 0xff, // frequencies['r']['a'] = 4095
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

        let mut tables = Tables::new();

        tables.clear();

        build_raw_frequencies(
            src,
            &mut tables.alphabet,
            &mut tables.frequencies_buf,
            &mut tables.raw_frequencies,
        );

        assert_eq!(tables.alphabet, expected_alphabet);
        assert_eq!(&tables.raw_frequencies[..], &expected_frequencies[..]);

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

        tables.clear();

        build_raw_frequencies(
            src,
            &mut tables.alphabet,
            &mut tables.frequencies_buf,
            &mut tables.raw_frequencies,
        );

        assert_eq!(tables.alphabet, expected_alphabet);
        assert_eq!(&tables.raw_frequencies[..], &expected_frequencies[..]);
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
