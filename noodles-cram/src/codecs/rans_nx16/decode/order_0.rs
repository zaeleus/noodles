use std::io;

use super::{
    build_symbol_table, read_alphabet, read_states, state_cumulative_frequency, state_renormalize,
    state_step,
};
use crate::{codecs::rans_nx16::ALPHABET_SIZE, io::reader::num::read_uint7};

const NORMALIZATION_BITS: u32 = 12;

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    let frequencies = read_frequencies(src)?;
    let cumulative_frequencies = build_cumulative_frequencies(&frequencies);

    let mut symbols = [0; 1 << NORMALIZATION_BITS];
    let mut steps = [0; 1 << NORMALIZATION_BITS];
    build_symbol_table(
        &frequencies,
        &cumulative_frequencies,
        NORMALIZATION_BITS,
        &mut symbols,
        &mut steps,
    )?;

    let mut states = read_states(src, state_count)?;

    for chunk in dst.chunks_mut(states.len()) {
        for (d, state) in chunk.iter_mut().zip(states.iter_mut()) {
            let f = state_cumulative_frequency(*state, NORMALIZATION_BITS) as usize;

            *d = symbols[f];
            *state = state_step(*state, steps[f], NORMALIZATION_BITS);
            *state = state_renormalize(*state, src)?;
        }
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
