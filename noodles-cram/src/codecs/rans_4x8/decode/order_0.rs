use std::io;

use super::{
    Symbols, order_1, read_states, state_cumulative_frequency, state_renormalize, state_step,
};
use crate::{
    codecs::rans_4x8::{ALPHABET_SIZE, LOWER_BOUND, STATE_COUNT},
    io::reader::num::{read_itf8_as, read_u8},
};

#[derive(Clone, Copy, Default)]
struct Entry {
    frequency: u16,
    offset: u16,
}

type Entries = [Entry; 4096];

// Outputs shorter than this are decoded with a table of entries by symbol, as order 1 does,
// instead of by cumulative frequency. Filling the larger table costs more than it saves for them.
// This is adapted from pasta (<https://github.com/DylanCosto/pasta>).
const MIN_ENTRIES_BY_FREQUENCY_LEN: usize = 2048;

pub fn decode(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    if dst.len() < MIN_ENTRIES_BY_FREQUENCY_LEN {
        return decode_with_entries_by_symbol(src, dst);
    }

    let mut symbols = [0; 4096];
    let mut entries = [Entry::default(); 4096];

    read_tables(&mut src, &mut symbols, &mut entries)?;

    let mut states = read_states(&mut src)?;
    let (chunks, remainder) = dst.as_chunks_mut::<STATE_COUNT>();

    let mut iter = chunks.iter_mut();

    while let Some(buf) = src.first_chunk::<8>() {
        let Some(chunk) = iter.next() else {
            break;
        };

        let mut indices = [0; STATE_COUNT];

        for (i, state) in indices.iter_mut().zip(&mut states) {
            let f = state_cumulative_frequency(*state);
            *i = usize::from(f);
            let entry = entries[*i];
            *state = state_step(*state, entry.frequency, entry.offset);
        }

        let n = states_renormalize(&mut states, buf);
        src = &src[n..];

        for (d, i) in chunk.iter_mut().zip(indices) {
            *d = symbols[i];
        }
    }

    for chunk in iter.map(|chunk| chunk.as_mut_slice()).chain([remainder]) {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            let f = state_cumulative_frequency(*state);
            let i = usize::from(f);

            let sym = symbols[i];
            *d = sym;

            let entry = entries[i];
            *state = state_step(*state, entry.frequency, entry.offset);
            *state = state_renormalize(*state, &mut src)?;
        }
    }

    Ok(())
}

fn decode_with_entries_by_symbol(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let mut symbols = [0; 4096];
    let mut entries = [order_1::Entry::default(); ALPHABET_SIZE];

    order_1::read_tables(&mut src, &mut symbols, &mut entries)?;

    let mut states = read_states(&mut src)?;
    let (chunks, remainder) = dst.as_chunks_mut::<STATE_COUNT>();

    let mut iter = chunks.iter_mut();

    while let Some(buf) = src.first_chunk::<8>() {
        let Some(chunk) = iter.next() else {
            break;
        };

        for (d, state) in chunk.iter_mut().zip(&mut states) {
            *d = decode_symbol(&symbols, &entries, state);
        }

        let n = states_renormalize(&mut states, buf);
        src = &src[n..];
    }

    for chunk in iter.map(|chunk| chunk.as_mut_slice()).chain([remainder]) {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            *d = decode_symbol(&symbols, &entries, state);
            *state = state_renormalize(*state, &mut src)?;
        }
    }

    Ok(())
}

fn decode_symbol(symbols: &Symbols, entries: &order_1::Entries, state: &mut u32) -> u8 {
    let c = state_cumulative_frequency(*state);
    let sym = symbols[usize::from(c)];

    let entry = entries[usize::from(sym)];
    // A malformed table can list a symbol twice, leaving `c` below the symbol's last entry.
    let offset = c.wrapping_sub(entry.cumulative_frequency);
    *state = state_step(*state, entry.frequency, offset);

    sym
}

fn read_tables(src: &mut &[u8], symbols: &mut Symbols, entries: &mut Entries) -> io::Result<()> {
    const NUL: u8 = 0x00;

    let mut sym = read_u8(src)?;
    let mut prev_sym = sym;
    let mut cumulative_frequency = 0;

    loop {
        let f = read_itf8_as(src)?;
        fill_symbol(sym, f, &mut cumulative_frequency, symbols, entries)?;

        sym = read_u8(src)?;

        if sym == NUL {
            break;
        }

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            for _ in 0..len {
                let f = read_itf8_as(src)?;
                fill_symbol(sym, f, &mut cumulative_frequency, symbols, entries)?;
                sym += 1;
            }
        }

        prev_sym = sym;
    }

    match cumulative_frequency {
        4095 => {
            symbols[4095] = symbols[4094];

            entries[4095] = Entry {
                frequency: entries[4094].frequency,
                offset: entries[4094].offset + 1,
            };

            Ok(())
        }
        4096 => Ok(()),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid frequency table",
        )),
    }
}

fn fill_symbol(
    sym: u8,
    frequency: u16,
    cumulative_frequency: &mut usize,
    symbols: &mut Symbols,
    entries: &mut Entries,
) -> io::Result<()> {
    if frequency == 0 {
        return Ok(());
    }

    let start = *cumulative_frequency;
    let end = start + usize::from(frequency);

    if end > symbols.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid frequency table",
        ));
    }

    symbols[start..end].fill(sym);

    for (i, dst) in entries[start..end].iter_mut().enumerate() {
        *dst = Entry {
            frequency,
            offset: i as u16,
        };
    }

    *cumulative_frequency = end;

    Ok(())
}

pub(super) fn states_renormalize(states: &mut [u32; STATE_COUNT], buf: &[u8; 8]) -> usize {
    let mut i = 0;

    for state in states {
        let next_state = (*state << 8) | u32::from(buf[i]);
        let n = usize::from(*state < LOWER_BOUND);
        *state = [*state, next_state][n];
        i += n;

        if *state < LOWER_BOUND {
            *state = (*state << 8) | u32::from(buf[i]);
            i += 1;
        }
    }

    i
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::codecs::rans_4x8::{self, Order};

    fn build_src(len: usize) -> Vec<u8> {
        let mut x = 0x9e3779b9_u32;

        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 17;
                x ^= x << 5;
                33 + (x % 41) as u8
            })
            .collect()
    }

    #[test]
    fn test_decode_with_either_table() -> io::Result<()> {
        const HEADER_SIZE: usize = 9;

        let data = build_src(4099);
        let mut encoder = rans_4x8::Encoder::default();

        for len in [
            1,
            3,
            4,
            5,
            MIN_ENTRIES_BY_FREQUENCY_LEN - 1,
            MIN_ENTRIES_BY_FREQUENCY_LEN,
            MIN_ENTRIES_BY_FREQUENCY_LEN + 1,
            data.len(),
        ] {
            let src = &data[..len];
            let encoded = encoder.encode(Order::Zero, src)?;

            assert_eq!(rans_4x8::decode(encoded)?, src, "len = {len}");

            let mut actual = vec![0; len];
            decode_with_entries_by_symbol(&encoded[HEADER_SIZE..], &mut actual)?;
            assert_eq!(actual, src, "len = {len}");
        }

        Ok(())
    }

    #[test]
    fn test_decode_with_either_table_and_a_total_frequency_of_4095() -> io::Result<()> {
        // frequencies['a'] = 4000, frequencies['c'] = 95; and states whose cumulative frequency
        // is the last one, 4095.
        let mut src = vec![b'a', 0x8f, 0xa0, b'c', 0x5f, 0x00];

        for _ in 0..STATE_COUNT {
            src.extend((LOWER_BOUND | 0x0fff).to_le_bytes());
        }

        src.extend(build_src(2 * MIN_ENTRIES_BY_FREQUENCY_LEN));

        for len in [7, MIN_ENTRIES_BY_FREQUENCY_LEN] {
            let mut expected = vec![0; len];
            decode(&src, &mut expected)?;

            let mut actual = vec![0; len];
            decode_with_entries_by_symbol(&src, &mut actual)?;

            assert_eq!(actual[..STATE_COUNT], *b"cccc");
            assert_eq!(actual, expected, "len = {len}");
        }

        Ok(())
    }

    #[test]
    fn test_decode_with_a_repeated_symbol() {
        // frequencies['a'] = 2000, then frequencies['a'] = 2095.
        let mut src = vec![b'a', 0x87, 0xd0, b'a', 0x88, 0x2f, 0x00];

        for _ in 0..STATE_COUNT {
            src.extend(LOWER_BOUND.to_le_bytes());
        }

        src.extend([0; 16]);

        let mut dst = [0; STATE_COUNT];
        decode(&src, &mut dst).unwrap();
        assert_eq!(dst, *b"aaaa");
    }

    #[test]
    fn test_decode_with_truncated_input() -> io::Result<()> {
        let src = build_src(100);
        let mut encoder = rans_4x8::Encoder::default();
        let encoded = encoder.encode(Order::Zero, &src)?;

        for n in 0..encoded.len() {
            assert!(rans_4x8::decode(&encoded[..n]).is_err(), "n = {n}");
        }

        Ok(())
    }
}
