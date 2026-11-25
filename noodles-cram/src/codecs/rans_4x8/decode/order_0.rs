use std::io;

use super::{
    read_states, state_cumulative_frequency, state_renormalize, state_step, states_renormalize,
};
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
type CumulativeFrequenciesSymbolsTable = [u8; 4096];

pub fn decode(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let mut frequencies = [Frequency::default(); ALPHABET_SIZE];
    read_frequencies(&mut src, &mut frequencies)?;

    let mut cumulative_frequencies_symbols_table = [0; 4096];
    fill_tables(&mut frequencies, &mut cumulative_frequencies_symbols_table);

    let mut states = read_states(&mut src)?;
    let (chunks, remainder) = dst.as_chunks_mut::<STATE_COUNT>();

    for chunk in chunks {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            let f = state_cumulative_frequency(*state);
            let sym = cumulative_frequencies_symbols_table[usize::from(f)];

            *d = sym;

            let entry = frequencies[usize::from(sym)];
            *state = state_step(*state, entry.frequency, entry.cumulative_frequency);
        }

        states_renormalize(&mut states, &mut src)?;
    }

    for (d, state) in remainder.iter_mut().zip(&mut states) {
        let f = state_cumulative_frequency(*state);
        let sym = cumulative_frequencies_symbols_table[usize::from(f)];

        *d = sym;

        let entry = frequencies[usize::from(sym)];
        *state = state_step(*state, entry.frequency, entry.cumulative_frequency);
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

pub(super) fn fill_tables(
    frequencies: &mut Frequencies,
    cumulative_frequencies_symbols_table: &mut CumulativeFrequenciesSymbolsTable,
) {
    let mut cumulative_frequency = 0;

    for (sym, entry) in frequencies.iter_mut().enumerate() {
        entry.cumulative_frequency = cumulative_frequency as u16;

        if entry.frequency != 0 {
            let next_cumulative_frequency = cumulative_frequency + usize::from(entry.frequency);
            let range = cumulative_frequency..next_cumulative_frequency;
            let dst = &mut cumulative_frequencies_symbols_table[range];
            dst.fill(sym as u8);
            cumulative_frequency = next_cumulative_frequency;
        }
    }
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

    #[test]
    fn test_fill_tables() {
        let mut frequencies = [Frequency::default(); ALPHABET_SIZE];
        frequencies[usize::from(b'a')] = Frequency {
            frequency: 5,
            cumulative_frequency: 0,
        };
        frequencies[usize::from(b'b')] = Frequency {
            frequency: 2,
            cumulative_frequency: 0,
        };
        frequencies[usize::from(b'c')] = Frequency {
            frequency: 1,
            cumulative_frequency: 0,
        };
        frequencies[usize::from(b'd')] = Frequency {
            frequency: 1,
            cumulative_frequency: 0,
        };
        frequencies[usize::from(b'r')] = Frequency {
            frequency: 2,
            cumulative_frequency: 0,
        };

        let mut cumulative_frequencies_symbols_table = [0; 4096];
        fill_tables(&mut frequencies, &mut cumulative_frequencies_symbols_table);

        let mut expected = [0; ALPHABET_SIZE];
        expected[..usize::from(b'b')].fill(0);
        expected[usize::from(b'b')..usize::from(b'c')].fill(5);
        expected[usize::from(b'c')..usize::from(b'd')].fill(7);
        expected[usize::from(b'd')..usize::from(b'e')].fill(8);
        expected[usize::from(b'e')..usize::from(b's')].fill(9);
        expected[usize::from(b's')..].fill(11);

        assert_eq!(frequencies.map(|e| e.cumulative_frequency), expected);
    }
}
