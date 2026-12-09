use std::io;

use super::{
    cumulative_frequencies_symbol, invalid_state_count, read_alphabet, read_states,
    state_cumulative_frequency, state_renormalize, state_step,
};
use crate::{codecs::rans_nx16::ALPHABET_SIZE, io::reader::num::read_uint7};

const NORMALIZATION_BITS: u32 = 12;

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    let frequencies = read_frequencies(src)?;
    let cumulative_frequencies = build_cumulative_frequencies(&frequencies);

    match state_count {
        4 => decode_with_states::<4>(src, dst, &frequencies, &cumulative_frequencies),
        32 => decode_with_states::<32>(src, dst, &frequencies, &cumulative_frequencies),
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
    frequencies: &[u32; ALPHABET_SIZE],
    cumulative_frequencies: &[u32; ALPHABET_SIZE],
) -> io::Result<()> {
    let decode_symbol = |state: &mut u32| {
        let f = state_cumulative_frequency(*state, NORMALIZATION_BITS);
        let sym = cumulative_frequencies_symbol(cumulative_frequencies, f);

        let i = usize::from(sym);

        *state = state_step(
            *state,
            frequencies[i],
            cumulative_frequencies[i],
            NORMALIZATION_BITS,
        );

        sym
    };

    let mut states = read_states::<N>(src)?;

    let (chunks, last_chunk) = dst.as_chunks_mut::<N>();

    for chunk in chunks {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            *d = decode_symbol(state);
            *state = state_renormalize(*state, src)?;
        }
    }

    for (d, state) in last_chunk.iter_mut().zip(&mut states) {
        *d = decode_symbol(state);
        *state = state_renormalize(*state, src)?;
    }

    Ok(())
}

pub fn normalize_frequencies(frequencies: &mut [u32; ALPHABET_SIZE], bits: u32) {
    let mut sum: u32 = frequencies.iter().sum();

    if sum == 0 || sum == (1 << bits) {
        return;
    }

    let mut shift = 0;

    while sum < (1 << bits) {
        sum *= 2;
        shift += 1;
    }

    for f in frequencies {
        *f <<= shift;
    }
}

fn read_frequencies(src: &mut &[u8]) -> io::Result<[u32; ALPHABET_SIZE]> {
    let alphabet = read_alphabet(src)?;

    let mut frequencies = [0; ALPHABET_SIZE];

    for (i, frequency) in alphabet.iter().zip(&mut frequencies) {
        if *i {
            *frequency = read_uint7(src)?;
        }
    }

    normalize_frequencies(&mut frequencies, NORMALIZATION_BITS);

    Ok(frequencies)
}

pub(super) fn build_cumulative_frequencies(
    frequencies: &[u32; ALPHABET_SIZE],
) -> [u32; ALPHABET_SIZE] {
    let mut cumulative_frequencies = [0; ALPHABET_SIZE];

    let mut f = cumulative_frequencies[0];

    for (next_f, g) in cumulative_frequencies[1..].iter_mut().zip(frequencies) {
        *next_f = f + g;
        f = *next_f;
    }

    cumulative_frequencies
}
