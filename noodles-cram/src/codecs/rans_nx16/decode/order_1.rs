use std::io;

use super::{
    build_symbol_table, order_0, read_alphabet, read_states, split_off, state_cumulative_frequency,
    state_renormalize, state_step,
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
    let tables = SymbolTables::new(&frequencies, &cumulative_frequencies, bits)?;

    let mut states = read_states(src, state_count)?;
    let mut prev_syms = vec![0; state_count];

    let chunk_size = dst.len() / state_count;

    for i in 0..chunk_size {
        for (j, (state, prev_sym)) in states.iter_mut().zip(&mut prev_syms).enumerate() {
            let f = state_cumulative_frequency(*state, bits);
            let (sym, step) = tables.get(*prev_sym, f);

            dst[j * chunk_size + i] = sym;

            *state = state_step(*state, step, bits);
            *state = state_renormalize(*state, src)?;

            *prev_sym = sym;
        }
    }

    let last_chunk = &mut dst[chunk_size * state_count..];
    let mut state = *states.last().unwrap();
    let mut prev_sym = *prev_syms.last().unwrap();

    for d in last_chunk {
        let f = state_cumulative_frequency(state, bits);
        let (sym, step) = tables.get(prev_sym, f);

        *d = sym;

        state = state_step(state, step, bits);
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

/// The decoding tables of every context, stored one after the other.
///
/// Only contexts with a nonzero frequency get a table of their own. The others share the table at
/// offset 0, built from all-zero frequencies, which decodes as the cumulative frequency scan did.
struct SymbolTables {
    symbols: Vec<u8>,
    steps: Vec<u32>,
    offsets: [usize; ALPHABET_SIZE],
}

impl SymbolTables {
    fn new(
        frequencies: &Frequencies,
        cumulative_frequencies: &CumulativeFrequencies,
        bits: u32,
    ) -> io::Result<Self> {
        const EMPTY: [u32; ALPHABET_SIZE] = [0; ALPHABET_SIZE];

        let size = 1 << bits;
        let is_used = |fs: &[u32; ALPHABET_SIZE]| fs.iter().any(|&f| f > 0);
        let len = size * (1 + frequencies.iter().filter(|fs| is_used(fs)).count());

        let mut symbols = vec![0; len];
        let mut steps = vec![0; len];
        let mut offsets = [0; ALPHABET_SIZE];

        let contexts = frequencies
            .iter()
            .zip(cumulative_frequencies)
            .zip(&mut offsets)
            .filter(|((fs, _), _)| is_used(fs));

        build_symbol_table(
            &EMPTY,
            &EMPTY,
            bits,
            &mut symbols[..size],
            &mut steps[..size],
        )?;

        let mut offset = size;

        for ((fs, gs), o) in contexts {
            let range = offset..offset + size;
            build_symbol_table(fs, gs, bits, &mut symbols[range.clone()], &mut steps[range])?;
            *o = offset;
            offset += size;
        }

        Ok(Self {
            symbols,
            steps,
            offsets,
        })
    }

    fn get(&self, prev_sym: u8, f: u32) -> (u8, u32) {
        let i = self.offsets[usize::from(prev_sym)] + f as usize;
        (self.symbols[i], self.steps[i])
    }
}

fn build_cumulative_frequencies(frequencies: &Frequencies) -> CumulativeFrequencies {
    let mut cumulative_frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for (f, g) in frequencies.iter().zip(&mut cumulative_frequencies) {
        *g = order_0::build_cumulative_frequencies(f);
    }

    cumulative_frequencies
}
