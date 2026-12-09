use std::io;

use super::{
    cumulative_frequencies_symbol, invalid_state_count, order_0, read_alphabet, read_states,
    split_off, state_cumulative_frequency, state_renormalize, state_step,
};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7, read_uint7_as},
};

type Frequencies = [[u32; ALPHABET_SIZE]; ALPHABET_SIZE];
type CumulativeFrequencies = Frequencies;

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
    let bits = read_frequencies(src, &mut frequencies)?;
    let cumulative_frequencies = build_cumulative_frequencies(&frequencies);

    match state_count {
        4 => decode_with_states::<4>(src, dst, &frequencies, &cumulative_frequencies, bits),
        32 => decode_with_states::<32>(src, dst, &frequencies, &cumulative_frequencies, bits),
        _ => Err(invalid_state_count(state_count)),
    }
}

/// Decodes with `N` states.
///
/// The state count is a constant, as in pasta (https://github.com/DylanCosto/pasta), so that the
/// states are an array and each round of `N` symbols is unrolled.
fn decode_with_states<const N: usize>(
    src: &mut &[u8],
    dst: &mut [u8],
    frequencies: &Frequencies,
    cumulative_frequencies: &CumulativeFrequencies,
    bits: u32,
) -> io::Result<()> {
    let decode_symbol = |state: &mut u32, prev_sym: u8| {
        let k = usize::from(prev_sym);

        let f = state_cumulative_frequency(*state, bits);
        let sym = cumulative_frequencies_symbol(&cumulative_frequencies[k], f);

        let l = usize::from(sym);

        *state = state_step(
            *state,
            frequencies[k][l],
            cumulative_frequencies[k][l],
            bits,
        );

        sym
    };

    let mut states = read_states::<N>(src)?;
    let mut prev_syms = [0; N];

    let chunk_size = dst.len() / N;

    for i in 0..chunk_size {
        for (j, (state, prev_sym)) in states.iter_mut().zip(&mut prev_syms).enumerate() {
            let sym = decode_symbol(state, *prev_sym);
            dst[j * chunk_size + i] = sym;
            *state = state_renormalize(*state, src)?;
            *prev_sym = sym;
        }
    }

    let last_chunk = &mut dst[chunk_size * N..];
    let (mut state, mut prev_sym) = (states[N - 1], prev_syms[N - 1]);

    for d in last_chunk {
        let sym = decode_symbol(&mut state, prev_sym);
        *d = sym;
        state = state_renormalize(state, src)?;
        prev_sym = sym;
    }

    Ok(())
}

fn read_frequencies(src: &mut &[u8], frequencies: &mut Frequencies) -> io::Result<u32> {
    const STATE_COUNT: usize = 4;

    let n = read_u8(src)?;
    let bits = u32::from(n >> 4);
    let is_compressed = (n & 0x01) != 0;

    if is_compressed {
        let uncompressed_size = read_uint7_as(src)?;
        let compressed_size = read_uint7_as(src)?;
        let mut compressed_data = split_off(src, compressed_size)?;
        let mut dst = vec![0; uncompressed_size];
        order_0::decode(&mut compressed_data, &mut dst, STATE_COUNT)?;
        read_frequencies_inner(&mut &dst[..], frequencies, bits)?;
    } else {
        read_frequencies_inner(src, frequencies, bits)?;
    }

    Ok(bits)
}

fn read_frequencies_inner(
    src: &mut &[u8],
    frequencies: &mut Frequencies,
    bits: u32,
) -> io::Result<()> {
    let alphabet = read_alphabet(src)?;

    for (_, fs) in alphabet.iter().zip(frequencies).filter(|(a, _)| **a) {
        let mut iter = alphabet.iter().zip(fs.iter_mut()).filter(|(b, _)| **b);

        while let Some((_, f)) = iter.next() {
            *f = read_uint7(src)?;

            if *f == 0 {
                let n = read_u8(src).map(usize::from)?;
                for _ in iter.by_ref().take(n) {}
            }
        }

        order_0::normalize_frequencies(fs, bits);
    }

    Ok(())
}

fn build_cumulative_frequencies(frequencies: &Frequencies) -> CumulativeFrequencies {
    let mut cumulative_frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for (f, g) in frequencies.iter().zip(&mut cumulative_frequencies) {
        *g = order_0::build_cumulative_frequencies(f);
    }

    cumulative_frequencies
}
