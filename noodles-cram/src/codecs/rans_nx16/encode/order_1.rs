use std::{array, io};

use super::{Symbol, order_0, state_renormalize, states_renormalize, write_alphabet, write_states};
use crate::{
    codecs::rans_nx16::{ALPHABET_SIZE, LOWER_BOUND},
    io::writer::num::{write_u8, write_uint7},
};

const CONTEXT_SIZE: usize = 2;
const NUL: u8 = 0x00;

pub fn encode<const N: usize>(src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let alphabet = build_alphabet(src);
    let (context_map, symbol_count) = build_context_map(&alphabet);

    let stride = symbol_count.next_power_of_two();
    let shift = stride.trailing_zeros();

    let raw_frequencies = build_raw_frequencies::<N>(src, &context_map, symbol_count, stride);
    let mut symbols = vec![Symbol::default(); symbol_count * stride];

    // bits = 12, no compression (0)
    write_u8(dst, 12 << 4)?;
    write_alphabet(dst, &alphabet)?;
    write_frequencies(dst, &raw_frequencies, symbol_count, stride, &mut symbols)?;

    let max_len = src.len();
    let mut buf = vec![[0; 2]; max_len];
    let mut start = max_len;

    let mut states = [LOWER_BOUND; N];

    let (chunks, remainder) = split_chunks::<N>(src);

    if !remainder.is_empty() {
        let state = states.last_mut().unwrap();

        for syms in remainder.windows(CONTEXT_SIZE).rev() {
            let i = usize::from(context_map[usize::from(syms[0])]);
            let j = usize::from(context_map[usize::from(syms[1])]);
            let symbol = &symbols[(i << shift) + j];
            let (s, n) = state_renormalize(*state, symbol.upper_bound(), &mut buf[start - 1]);
            *state = symbol.step(s);
            start -= n;
        }
    }

    let chunk_size = src.len() / N;

    // SAFETY: Each chunk is nonempty because `src.len() >= N`.
    let n = chunk_size - 1;
    let mut next_syms = chunks.map(|chunk| usize::from(context_map[usize::from(chunk[n])]));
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
            let curr_syms = src_chunk.map(|chunk| usize::from(context_map[usize::from(chunk[i])]));

            let syms = [
                &symbols[(curr_syms[0] << shift) + next_sym_chunk[0]],
                &symbols[(curr_syms[1] << shift) + next_sym_chunk[1]],
                &symbols[(curr_syms[2] << shift) + next_sym_chunk[2]],
                &symbols[(curr_syms[3] << shift) + next_sym_chunk[3]],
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
        let syms = next_sym_chunk.map(|sym| &symbols[sym]);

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

fn build_context_map(alphabet: &[bool; ALPHABET_SIZE]) -> ([u8; ALPHABET_SIZE], usize) {
    let mut context_map = [0; ALPHABET_SIZE];
    let mut count = 0;

    for (sym, &a) in alphabet.iter().enumerate() {
        if a {
            // SAFETY: `count < ALPHABET_SIZE`.
            context_map[sym] = count as u8;
            count += 1;
        }
    }

    (context_map, count)
}

fn write_frequencies(
    dst: &mut Vec<u8>,
    raw_frequencies: &[u32],
    symbol_count: usize,
    stride: usize,
    symbols: &mut [Symbol],
) -> io::Result<()> {
    let mut buf = [0; ALPHABET_SIZE];
    let frequencies = &mut buf[..symbol_count];

    for (fs, syms) in raw_frequencies
        .chunks_exact(stride)
        .zip(symbols.chunks_exact_mut(stride))
    {
        order_0::normalize_frequencies_into(&fs[..symbol_count], frequencies);
        write_context_frequencies(dst, frequencies)?;
        order_0::build_symbols(frequencies, &mut syms[..symbol_count]);
    }

    Ok(())
}

fn write_context_frequencies(dst: &mut Vec<u8>, frequencies: &[u16]) -> io::Result<()> {
    let mut i = 0;

    while i < frequencies.len() {
        let f = frequencies[i];

        if f == 0 {
            let start = i + 1;

            let len = frequencies[start..]
                .iter()
                .position(|&g| g != 0)
                .unwrap_or(frequencies.len() - start);

            write_u8(dst, 0)?;

            // SAFETY: `len < ALPHABET_SIZE`.
            write_u8(dst, len as u8)?;

            i = start + len;
        } else {
            write_uint7(dst, u32::from(f))?;
            i += 1;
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

fn build_raw_frequencies<const N: usize>(
    src: &[u8],
    context_map: &[u8; ALPHABET_SIZE],
    symbol_count: usize,
    stride: usize,
) -> Vec<u32> {
    const STRIPE_COUNT: usize = 2;

    let len = symbol_count * stride;
    let shift = stride.trailing_zeros();

    let mut frequencies = vec![0; len];
    let mut frequencies_buf = vec![0; len];

    let chunk_size = src.len() / N;

    for k in 0..N {
        let j = usize::from(context_map[usize::from(src[k * chunk_size])]);
        frequencies[j] += 1;
    }

    if let Some((&b0, rest)) = src.split_first() {
        let mut i = usize::from(context_map[usize::from(b0)]);
        let (pairs, remainder) = rest.as_chunks::<STRIPE_COUNT>();

        for &[b1, b2] in pairs {
            let j = usize::from(context_map[usize::from(b1)]);
            let k = usize::from(context_map[usize::from(b2)]);

            frequencies[(i << shift) + j] += 1;
            frequencies_buf[(j << shift) + k] += 1;

            i = k;
        }

        if let &[b] = remainder {
            let j = usize::from(context_map[usize::from(b)]);
            frequencies[(i << shift) + j] += 1;
        }

        for (d, s) in frequencies.iter_mut().zip(&frequencies_buf) {
            *d += *s;
        }
    }

    frequencies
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
    fn test_build_context_map() {
        let src = b"abracadabra";
        let alphabet = build_alphabet(src);
        let (context_map, symbol_count) = build_context_map(&alphabet);

        assert_eq!(symbol_count, 6);
        assert_eq!(context_map[usize::from(NUL)], 0);
        assert_eq!(context_map[usize::from(b'a')], 1);
        assert_eq!(context_map[usize::from(b'b')], 2);
        assert_eq!(context_map[usize::from(b'c')], 3);
        assert_eq!(context_map[usize::from(b'd')], 4);
        assert_eq!(context_map[usize::from(b'r')], 5);
    }

    #[test]
    fn test_write_frequencies() -> io::Result<()> {
        let src = b"abra";
        let alphabet = build_alphabet(src);
        let (context_map, symbol_count) = build_context_map(&alphabet);
        let stride = symbol_count.next_power_of_two();
        let frequencies = build_raw_frequencies::<4>(src, &context_map, symbol_count, stride);

        let mut dst = Vec::new();

        for fs in frequencies.chunks_exact(stride) {
            let f: Vec<_> = fs[..symbol_count].iter().map(|&f| f as u16).collect();
            write_context_frequencies(&mut dst, &f)?;
        }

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
    fn test_build_raw_frequencies() {
        fn frequencies_get_mut<'a>(
            frequencies: &'a mut [u32],
            context_map: &[u8; ALPHABET_SIZE],
            stride: usize,
            i: u8,
            j: u8,
        ) -> &'a mut u32 {
            &mut frequencies[usize::from(context_map[usize::from(i)]) * stride
                + usize::from(context_map[usize::from(j)])]
        }

        let src = b"abracadabra";
        let alphabet = build_alphabet(src);
        let (context_map, symbol_count) = build_context_map(&alphabet);
        let stride = symbol_count.next_power_of_two();

        let mut expected = vec![0; symbol_count * stride];
        *frequencies_get_mut(&mut expected, &context_map, stride, NUL, b'a') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, NUL, b'c') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, NUL, b'd') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, NUL, b'r') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'a', b'b') = 2;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'a', b'c') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'a', b'd') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'b', b'r') = 2;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'c', b'a') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'd', b'a') = 1;
        *frequencies_get_mut(&mut expected, &context_map, stride, b'r', b'a') = 2;

        assert_eq!(
            build_raw_frequencies::<4>(src, &context_map, symbol_count, stride),
            expected
        );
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
