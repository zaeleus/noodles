use std::io;

use super::{
    build_symbol_table, order_0, read_alphabet, read_states, split_off, state_cumulative_frequency,
    state_renormalize, state_step,
};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7, read_uint7_as},
};

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    let (bits, tables) = read_frequencies(src)?;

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

fn read_frequencies(src: &mut &[u8]) -> io::Result<(u32, SymbolTables)> {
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
        read_frequencies_inner(&mut &dst[..], bits).map(|tables| (bits, tables))
    } else {
        read_frequencies_inner(src, bits).map(|tables| (bits, tables))
    }
}

fn read_frequencies_inner(src: &mut &[u8], bits: u32) -> io::Result<SymbolTables> {
    let alphabet = read_alphabet(src)?;
    let context_count = alphabet.iter().filter(|&&a| a).count();
    let mut tables = SymbolTables::new(bits, context_count)?;

    for (k, _) in alphabet.iter().enumerate().filter(|(_, a)| **a) {
        let mut fs = [0; ALPHABET_SIZE];
        let mut iter = alphabet.iter().zip(fs.iter_mut()).filter(|(b, _)| **b);

        while let Some((_, f)) = iter.next() {
            *f = read_uint7(src)?;

            if *f == 0 {
                let n = read_u8(src).map(usize::from)?;
                for _ in iter.by_ref().take(n) {}
            }
        }

        order_0::normalize_frequencies(&mut fs, bits);
        tables.push(k, &fs)?;
    }

    Ok(tables)
}

/// The decoding tables of every context, stored one after the other.
///
/// Each table has `1 << bits` slots. Only contexts with a nonzero frequency get a table of their
/// own; the others share the table at offset 0, built from all-zero frequencies, which decodes as
/// the cumulative frequency scan did.
struct SymbolTables {
    bits: u32,
    symbols: Vec<u8>,
    steps: Vec<u32>,
    offsets: [usize; ALPHABET_SIZE],
}

impl SymbolTables {
    fn new(bits: u32, context_count: usize) -> io::Result<Self> {
        // The shared table plus at most one table per context in the alphabet.
        let capacity = (context_count + 1) << bits;

        let mut tables = Self {
            bits,
            symbols: Vec::with_capacity(capacity),
            steps: Vec::with_capacity(capacity),
            offsets: [0; ALPHABET_SIZE],
        };

        tables.push_table(&[0; ALPHABET_SIZE])?;

        Ok(tables)
    }

    fn push(&mut self, prev_sym: usize, frequencies: &[u32; ALPHABET_SIZE]) -> io::Result<()> {
        if frequencies.iter().any(|&f| f > 0) {
            self.offsets[prev_sym] = self.symbols.len();
            self.push_table(frequencies)?;
        }

        Ok(())
    }

    /// Appends the table of one frequency distribution, as built by [`build_symbol_table`].
    fn push_table(&mut self, frequencies: &[u32; ALPHABET_SIZE]) -> io::Result<()> {
        let total: u64 = frequencies.iter().map(|&f| u64::from(f)).sum();

        // The ranges tile the table exactly, so each symbol fills its own run of slots.
        if total == 1 << self.bits {
            for (sym, &frequency) in (0..=u8::MAX).zip(frequencies) {
                if frequency == 0 {
                    continue;
                }

                u16::try_from(frequency).map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid rANS Nx16 symbol frequency",
                    )
                })?;

                self.symbols
                    .resize(self.symbols.len() + frequency as usize, sym);
                self.steps
                    .extend((0..frequency).map(|offset| (frequency << 16) | offset));
            }

            return Ok(());
        }

        let start = self.symbols.len();
        let end = start + (1 << self.bits);

        self.symbols.resize(end, 0);
        self.steps.resize(end, 0);

        let cumulative_frequencies = order_0::build_cumulative_frequencies(frequencies);

        build_symbol_table(
            frequencies,
            &cumulative_frequencies,
            self.bits,
            &mut self.symbols[start..],
            &mut self.steps[start..],
        )
    }

    fn get(&self, prev_sym: u8, f: u32) -> (u8, u32) {
        let i = self.offsets[usize::from(prev_sym)] + f as usize;
        (self.symbols[i], self.steps[i])
    }
}
