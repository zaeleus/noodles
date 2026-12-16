use std::io;

use super::{Symbols, read_states, state_cumulative_frequency, state_renormalize, state_step};
use crate::{
    codecs::rans_4x8::{LOWER_BOUND, STATE_COUNT},
    io::reader::num::{read_itf8_as, read_u8},
};

#[derive(Clone, Copy, Default)]
struct Entry {
    frequency: u16,
    offset: u16,
}

type Entries = [Entry; 4096];

pub fn decode(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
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

        if sym <= prev_sym {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid frequency table",
            ));
        }

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            let end = sym
                .checked_add(len)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid run length"))?;

            for s in sym..end {
                let f = read_itf8_as(src)?;
                fill_symbol(s, f, &mut cumulative_frequency, symbols, entries)?;
            }

            sym = end;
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
