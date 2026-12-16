use std::io::{self, Write};

use super::{Symbol, header, state_renormalize, states_renormalize, write_header, write_states};
use crate::{
    codecs::rans_4x8::{ALPHABET_SIZE, LOWER_BOUND, Order, STATE_COUNT},
    io::writer::num::{write_itf8, write_u8},
};

type RawFrequencies = [u32; ALPHABET_SIZE];
type Frequencies = [u16; ALPHABET_SIZE]; // F
type Symbols = [Symbol; ALPHABET_SIZE];

// § 2.1 "Frequency table" (2023-03-15): "The total sum of symbol frequencies are normalised to add
// up to 4095."
const SCALING_FACTOR: u16 = 4095;

pub fn encode(src: &[u8], buf: &mut Vec<u8>, dst: &mut Vec<u8>) -> io::Result<()> {
    let frequencies = if src.is_empty() {
        let mut frequencies = [0; ALPHABET_SIZE];
        frequencies[0] = SCALING_FACTOR;
        frequencies
    } else {
        let raw_frequencies = build_raw_frequencies(src);
        normalize_frequencies(&raw_frequencies)
    };

    let mut symbols = [Symbol::default(); ALPHABET_SIZE];
    build_symbols(&frequencies, &mut symbols);

    let (chunks, remainder) = src.as_chunks::<STATE_COUNT>();

    let max_len = (chunks.len() + 1) * 8;

    if buf.len() < max_len {
        buf.resize(max_len, 0);
    }

    let mut len = 0;
    let mut states = [LOWER_BOUND; STATE_COUNT];

    for (state, &sym) in states.iter_mut().zip(remainder).rev() {
        let symbol = &symbols[usize::from(sym)];
        let (s, n) = state_renormalize(*state, symbol.upper_bound(), &mut buf[len..]);
        *state = symbol.step(s);
        len += n;
    }

    for chunk in chunks.iter().rev() {
        let syms = chunk.map(|sym| &symbols[usize::from(sym)]);

        // SAFETY: `len + 8 <= buf.len()`.
        let chunk_dst = buf[len..].first_chunk_mut().unwrap();
        len += states_renormalize(&mut states, syms.map(|s| s.upper_bound()), chunk_dst);

        for (state, sym) in states.iter_mut().zip(syms) {
            *state = sym.step(*state);
        }
    }

    dst.clear();
    dst.resize(header::SIZE, 0);

    write_frequencies(dst, &frequencies)?;
    write_states(dst, &states)?;
    dst.extend(buf[..len].iter().rev());

    let compressed_size = dst[header::SIZE..].len();
    // SAFETY: `dst.len() >= header::SIZE`.
    let header_dst = dst.first_chunk_mut().unwrap();
    write_header(header_dst, Order::Zero, compressed_size, src.len())?;

    Ok(())
}

pub fn write_frequencies<W>(writer: &mut W, frequencies: &Frequencies) -> io::Result<()>
where
    W: Write,
{
    const NUL: u8 = 0x00;

    let mut iter = frequencies.iter().enumerate();
    let mut prev_sym = None;

    while let Some((sym, &f)) = iter.next() {
        if f == 0 {
            continue;
        }

        // SAFETY: `sym < ALPHABET_SIZE`.
        write_u8(writer, sym as u8)?;

        if sym > 0 && prev_sym == Some(sym - 1) {
            let i = sym + 1;

            let len = frequencies[i..]
                .iter()
                .position(|&g| g == 0)
                .unwrap_or(ALPHABET_SIZE - i);

            // SAFETY: `len < ALPHABET_SIZE`.
            write_u8(writer, len as u8)?;

            write_itf8(writer, i32::from(f))?;

            for (sym, &g) in iter.by_ref().take(len) {
                write_itf8(writer, i32::from(g))?;
                prev_sym = Some(sym);
            }

            continue;
        }

        write_itf8(writer, i32::from(f))?;

        prev_sym = Some(sym);
    }

    write_u8(writer, NUL)?;

    Ok(())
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
    let (max_index, sum) = describe_frequencies(raw_frequencies);

    if sum == 0 {
        return [0; ALPHABET_SIZE];
    }

    let mut normalized_frequencies = [0; ALPHABET_SIZE];
    let mut scale = (u64::from(SCALING_FACTOR) << 32).div_ceil(sum);

    loop {
        let mut normalized_sum = 0;

        for (&f, g) in raw_frequencies.iter().zip(&mut normalized_frequencies) {
            let normalized_frequency = ((u64::from(f) * scale) >> 32) as u16;
            // SAFETY: `normalized_frequency <= SCALING_FACTOR`.
            *g = normalized_frequency.max(u16::from(f > 0));

            normalized_sum += *g;
        }

        if normalized_sum < SCALING_FACTOR {
            normalized_frequencies[max_index] += SCALING_FACTOR - normalized_sum;
            break;
        } else if normalized_sum - SCALING_FACTOR > normalized_frequencies[max_index] / 2 {
            scale = scale * u64::from(SCALING_FACTOR) / u64::from(normalized_sum);
        } else {
            normalized_frequencies[max_index] -= normalized_sum - SCALING_FACTOR;
            break;
        }
    }

    normalized_frequencies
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

pub(super) fn build_symbols(frequencies: &Frequencies, symbols: &mut Symbols) {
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
    fn test_encode() -> io::Result<()> {
        // § 14.4.2 Frequency table, Order-0 encoding (2020-07-22)
        let data = b"abracadabra";
        let mut buf = Vec::new();
        let mut actual = Vec::new();
        encode(data, &mut buf, &mut actual)?;

        let expected = [
            // header
            0x00, // order = 0
            0x1f, 0x00, 0x00, 0x00, // compressed size = 31
            0x0b, 0x00, 0x00, 0x00, // uncompressed size = 11
            // frequency table
            0x61, // sym = 'a'
            0x87, 0x47, // f['a'] = 1863
            0x62, // sym = 'b'
            0x02, // rle = 2
            0x82, 0xe8, // f['b'] = 744
            0x81, 0x74, // f['c'] = 372
            0x81, 0x74, // f['d'] = 372
            0x72, // 'r'
            0x82, 0xe8, // f['r'] = 744
            0x00, // end
            // compressed blob
            0xd2, 0x02, 0xa4, 0x42, // states[0]
            0x0d, 0x3a, 0x52, 0x21, // states[1]
            0xd0, 0xfe, 0xa1, 0x42, // states[2]
            0x40, 0xa6, 0x6a, 0x02, // states[3]
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_write_frequencies() -> io::Result<()> {
        fn t(src: &[u8], expected: &[u8]) -> io::Result<()> {
            let raw_frequencies = build_raw_frequencies(src);
            let frequencies = normalize_frequencies(&raw_frequencies);

            let mut actual = Vec::new();
            write_frequencies(&mut actual, &frequencies)?;

            assert_eq!(actual, expected);

            Ok(())
        }

        // § 2.1.1 "Frequency table: Order-0 encoding" (2023-03-15)
        t(
            b"abracadabra",
            &[
                b'a', // sym = 'a'
                0x87, 0x47, // f['a'] = 1863
                b'b', // sym = 'b'
                0x02, // rle = 2
                0x82, 0xe8, // f['b'] = 744
                0x81, 0x74, // f['c'] = 372
                0x81, 0x74, // f['d'] = 372
                b'r', // 'r'
                0x82, 0xe8, // f['r'] = 744
                0x00, // end
            ],
        )?;

        t(
            &[0x01],
            &[
                0x01, // sym = 0x01
                0x8f, 0xff, // f[0x01] = 4095
                0x00, // end
            ],
        )?;

        t(
            &[0xfd, 0xfe, 0xff],
            &[
                0xfd, // sym = 0xfd
                0x85, 0x55, // f[0xfd] = 1365
                0xfe, // sym = 0xfe
                0x01, // rle = 1
                0x85, 0x55, // f[0xfe] = 1365
                0x85, 0x55, // f[0xff] = 1365
                0x00, // end
            ],
        )?;

        Ok(())
    }

    #[test]
    fn test_build_raw_frequencies() {
        // § 2.1.1 "Frequency table: Order-0 encoding" (2023-03-15)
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
        let mut raw_frequencies = [0; ALPHABET_SIZE];
        raw_frequencies[usize::from(b'a')] = 5;
        raw_frequencies[usize::from(b'b')] = 2;
        raw_frequencies[usize::from(b'c')] = 1;
        raw_frequencies[usize::from(b'd')] = 1;
        raw_frequencies[usize::from(b'r')] = 2;

        let actual = normalize_frequencies(&raw_frequencies);

        let mut expected = [0; ALPHABET_SIZE];
        expected[usize::from(b'a')] = 1863;
        expected[usize::from(b'b')] = 744;
        expected[usize::from(b'c')] = 372;
        expected[usize::from(b'd')] = 372;
        expected[usize::from(b'r')] = 744;

        assert_eq!(actual, expected);

        let raw_frequencies = [0; ALPHABET_SIZE];
        assert_eq!(normalize_frequencies(&raw_frequencies), [0; ALPHABET_SIZE]);

        let mut raw_frequencies = [1; ALPHABET_SIZE];
        raw_frequencies[..32].fill(1024);

        let mut expected = [1; ALPHABET_SIZE];
        expected[..31].fill(121);
        expected[31] = 120;

        assert_eq!(normalize_frequencies(&raw_frequencies), expected);
    }
}
