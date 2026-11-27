use std::io;

use super::{read_states, state_cumulative_frequency, state_renormalize, states_renormalize};
use crate::{
    codecs::rans_4x8::{ALPHABET_SIZE, STATE_COUNT},
    io::reader::num::{read_itf8_as, read_u8},
};

#[derive(Clone, Copy, Default)]
pub(super) struct Frequency {
    pub(super) frequency: u16,
    pub(super) cumulative_frequency: u16,
}

pub(super) type Frequencies = [Frequency; ALPHABET_SIZE]; // (F, C)
pub(super) type CumulativeFrequenciesSymbolsTable = [u8; 4096];

#[derive(Clone, Copy, Default)]
struct Entry {
    frequency: u16,
    offset: u16,
}

type Entries = [Entry; 4096];

pub fn decode(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let mut frequencies = [Frequency::default(); ALPHABET_SIZE];
    read_frequencies(&mut src, &mut frequencies)?;

    let mut cumulative_frequencies_symbols_table = [0; 4096];
    let mut entries = [Entry::default(); 4096];
    fill_tables(
        &frequencies,
        &mut cumulative_frequencies_symbols_table,
        &mut entries,
    );

    let mut states = read_states(&mut src)?;
    let (chunks, remainder) = dst.as_chunks_mut::<STATE_COUNT>();

    for chunk in chunks {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            let f = state_cumulative_frequency(*state);
            let i = usize::from(f);

            let sym = cumulative_frequencies_symbols_table[i];
            *d = sym;

            let entry = entries[i];
            *state = state_step(*state, entry.frequency, entry.offset);
        }

        states_renormalize(&mut states, &mut src)?;
    }

    for (d, state) in remainder.iter_mut().zip(&mut states) {
        let f = state_cumulative_frequency(*state);
        let i = usize::from(f);

        let sym = cumulative_frequencies_symbols_table[i];
        *d = sym;

        let entry = entries[i];
        *state = state_step(*state, entry.frequency, entry.offset);
        *state = state_renormalize(*state, &mut src)?;
    }

    Ok(())
}

pub(super) fn read_frequencies(src: &mut &[u8], frequencies: &mut Frequencies) -> io::Result<()> {
    const NUL: u8 = 0x00;

    let mut sym = read_u8(src)?;
    let mut prev_sym = sym;

    loop {
        let f = read_itf8_as(src)?;
        frequencies[usize::from(sym)].frequency = f;

        sym = read_u8(src)?;

        if sym == NUL {
            break;
        }

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            for _ in 0..len {
                let f = read_itf8_as(src)?;
                frequencies[usize::from(sym)].frequency = f;
                sym += 1;
            }
        }

        prev_sym = sym;
    }

    Ok(())
}

fn fill_tables(
    frequencies: &Frequencies,
    symbols: &mut CumulativeFrequenciesSymbolsTable,
    entries: &mut Entries,
) {
    let mut cumulative_frequency = 0;

    for (sym, entry) in frequencies.iter().enumerate() {
        fill_symbol(
            sym as u8,
            entry.frequency,
            &mut cumulative_frequency,
            symbols,
            entries,
        );
    }
}

fn fill_symbol(
    sym: u8,
    frequency: u16,
    cumulative_frequency: &mut usize,
    symbols: &mut CumulativeFrequenciesSymbolsTable,
    entries: &mut Entries,
) {
    if frequency == 0 {
        return;
    }

    let start = *cumulative_frequency;
    let end = start + usize::from(frequency);

    symbols[start..end].fill(sym);

    for (i, dst) in entries[start..end].iter_mut().enumerate() {
        *dst = Entry {
            frequency,
            offset: i as u16,
        };
    }

    *cumulative_frequency = end;
}

fn state_step(s: u32, frequency: u16, offset: u16) -> u32 {
    u32::from(frequency) * (s >> 12) + u32::from(offset)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_frequencies() -> io::Result<()> {
        let src = [
            b'a', // symbol = 'a'
            0x05, // frequencies['a'] = 5
            b'b', // symbol = 'b'
            0x02, // run length = 2
            0x02, // frequencies['b'] = 2
            0x01, // frequencies['c'] = 1
            0x01, // frequencies['d'] = 1
            b'r', // symbol = 'r'
            0x02, // frequencies['r'] = 2
            0x00, // EOF
        ];

        let mut expected = [0; ALPHABET_SIZE];
        expected[usize::from(b'a')] = 5;
        expected[usize::from(b'b')] = 2;
        expected[usize::from(b'c')] = 1;
        expected[usize::from(b'd')] = 1;
        expected[usize::from(b'r')] = 2;

        let mut frequencies = [Frequency::default(); ALPHABET_SIZE];
        read_frequencies(&mut &src[..], &mut frequencies)?;
        assert_eq!(frequencies.map(|e| e.frequency), expected);

        Ok(())
    }
}
