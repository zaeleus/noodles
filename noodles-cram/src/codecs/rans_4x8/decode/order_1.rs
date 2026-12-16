use std::io;

use super::{
    Symbols, order_0, read_states, state_cumulative_frequency, state_renormalize, state_step,
};
use crate::{
    codecs::rans_4x8::{ALPHABET_SIZE, STATE_COUNT},
    io::reader::num::{read_itf8_as, read_u8},
};

#[derive(Clone, Copy, Default)]
struct Entry {
    frequency: u16,
    cumulative_frequency: u16,
}

type Entries = [Entry; ALPHABET_SIZE];

struct Context {
    symbols: [u8; 4096],
    entries: Entries,
}

pub fn decode(mut src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let (context_map, contexts) = read_contexts(&mut src)?;

    let mut states = read_states(&mut src)?;
    let mut context_indices = [usize::from(context_map[0]); STATE_COUNT];

    let [chunk_0, chunk_1, chunk_2, chunk_3, chunk_4] = split_chunks(dst);
    let chunks = chunk_0.iter_mut().zip(chunk_1).zip(chunk_2).zip(chunk_3);

    for (((d0, d1), d2), d3) in chunks {
        let dsts = [d0, d1, d2, d3];

        for ((state, i), d) in states.iter_mut().zip(&mut context_indices).zip(dsts) {
            let ctx = contexts.get(*i).ok_or_else(invalid_context)?;

            let c = state_cumulative_frequency(*state);
            let sym = ctx.symbols[usize::from(c)];

            *d = sym;

            let j = usize::from(sym);
            let entry = ctx.entries[j];
            let offset = c - entry.cumulative_frequency;
            *state = state_step(*state, entry.frequency, offset);

            *i = usize::from(context_map[j]);
        }

        states_renormalize(&mut states, &mut src)?;
    }

    let mut state = states[3];
    let mut i = context_indices[3];

    for d in chunk_4 {
        let ctx = contexts.get(i).ok_or_else(invalid_context)?;

        let c = state_cumulative_frequency(state);
        let sym = ctx.symbols[usize::from(c)];

        *d = sym;

        let j = usize::from(sym);
        let entry = ctx.entries[j];
        let offset = c - entry.cumulative_frequency;
        state = state_step(state, entry.frequency, offset);
        state = state_renormalize(state, &mut src)?;

        i = usize::from(context_map[j]);
    }

    Ok(())
}

fn read_contexts(src: &mut &[u8]) -> io::Result<([u16; ALPHABET_SIZE], Vec<Context>)> {
    let mut context_map = [u16::MAX; ALPHABET_SIZE];
    let mut contexts = Vec::new();

    let mut sym = read_u8(src)?;
    let mut prev_sym = sym;

    loop {
        read_context(src, sym, &mut context_map, &mut contexts)?;

        sym = read_u8(src)?;

        if sym == 0 {
            break;
        }

        if sym <= prev_sym {
            return Err(invalid_context());
        }

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            let end = sym
                .checked_add(len)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid run length"))?;

            for s in sym..end {
                read_context(src, s, &mut context_map, &mut contexts)?;
            }

            sym = end;
        }

        prev_sym = sym;
    }

    Ok((context_map, contexts))
}

fn read_context(
    src: &mut &[u8],
    sym: u8,
    context_map: &mut [u16; ALPHABET_SIZE],
    contexts: &mut Vec<Context>,
) -> io::Result<()> {
    let i = usize::from(sym);
    let j = usize::from(context_map[i]);

    let ctx = if let Some(ctx) = contexts.get_mut(j) {
        ctx.symbols.fill(0);
        ctx
    } else {
        context_map[i] = contexts.len() as u16;

        // TODO: Use `Vec::push_mut` when MSRV >= 1.95.0.
        contexts.push(Context {
            entries: [Entry::default(); ALPHABET_SIZE],
            symbols: [0; 4096],
        });

        contexts.last_mut().unwrap()
    };

    read_tables(src, &mut ctx.symbols, &mut ctx.entries)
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

    entries[usize::from(sym)] = Entry {
        frequency,
        cumulative_frequency: start as u16,
    };

    *cumulative_frequency = end;

    Ok(())
}

fn split_chunks(dst: &mut [u8]) -> [&mut [u8]; 5] {
    let chunk_size = dst.len() / STATE_COUNT;

    let (left_chunk, right_chunk) = dst.split_at_mut(2 * chunk_size);
    let (chunk_0, chunk_1) = left_chunk.split_at_mut(chunk_size);
    let (chunk_2, chunk_3_4) = right_chunk.split_at_mut(chunk_size);
    let (chunk_3, chunk_4) = chunk_3_4.split_at_mut(chunk_size);

    [chunk_0, chunk_1, chunk_2, chunk_3, chunk_4]
}

fn states_renormalize(states: &mut [u32; STATE_COUNT], src: &mut &[u8]) -> io::Result<()> {
    if let Some(buf) = src.first_chunk::<8>() {
        let n = order_0::states_renormalize(states, buf);
        *src = &src[n..];
    } else {
        states_renormalize_generic(states, src)?;
    }

    Ok(())
}

fn states_renormalize_generic(states: &mut [u32; STATE_COUNT], src: &mut &[u8]) -> io::Result<()> {
    for state in states {
        *state = state_renormalize(*state, src)?;
    }

    Ok(())
}

fn invalid_context() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid context")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_contexts() -> io::Result<()> {
        const NUL: u8 = 0x00;

        // § 2.1.2 "Frequency table: Order-1 encoding" (563e8ab 2025-04-07):
        // "abracadabraabracadabraabracadabraabracadabrad".
        let src = [
            0x00, // symbols[0] = '\0' {
            b'a', // symbols[1] = 'a'
            0x8f, 0xff, // frequencies['\0']['a'] = 4095
            0x00, // }
            b'a', // symbols[0] = 'a' {
            b'a', // symbols[1] = 'a'
            0x82, 0x66, // frequencies['a']['a'] = 614
            b'b', // symbols[1] = 'b'
            0x02, // run length = 2
            0x86, 0x67, // frequencies['a']['b'] = 1639
            0x83, 0x33, // frequencies['a']['c'] = 819
            0x83, 0xff, // frequencies['a']['d'] = 1023
            0x00, // }
            b'b', // symbols[0] = 'b' {
            0x02, // run length = 2
            b'r', // symbols[1] = 'r'
            0x8f, 0xff, // frequencies['b']['r'] = 4095
            0x00, // }
            //    // symbols[0] = 'c' {
            b'a', //  symbols[1] = 'a'
            0x8f, 0xff, // frequencies['c']['a'] = 4095
            0x00, // }
            //    // symbols[0] = 'd' {
            b'a', //  symbols[1] = 'a'
            0x8f, 0xff, // frequencies['d']['a'] = 4095
            0x00, // }
            b'r', // symbols[0] = 'r' {
            b'a', //  symbols[1] = 'a'
            0x8f, 0xff, // frequencies['r']['a'] = 4095
            0x00, // }
            0x00, // EOF
        ];

        let (context_map, contexts) = read_contexts(&mut &src[..])?;

        let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

        for (i, &j) in context_map.iter().enumerate() {
            if let Some(ctx) = contexts.get(usize::from(j)) {
                frequencies[i] = ctx.entries.map(|e| e.frequency);
            }
        }

        let mut expected = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        expected[usize::from(NUL)][usize::from(b'a')] = 4095;
        expected[usize::from(b'a')][usize::from(b'a')] = 614;
        expected[usize::from(b'a')][usize::from(b'b')] = 1639;
        expected[usize::from(b'a')][usize::from(b'c')] = 819;
        expected[usize::from(b'a')][usize::from(b'd')] = 1023;
        expected[usize::from(b'b')][usize::from(b'r')] = 4095;
        expected[usize::from(b'c')][usize::from(b'a')] = 4095;
        expected[usize::from(b'd')][usize::from(b'a')] = 4095;
        expected[usize::from(b'r')][usize::from(b'a')] = 4095;

        assert_eq!(frequencies, expected);

        Ok(())
    }

    #[test]
    fn test_read_tables() -> io::Result<()> {
        let src = [
            b'a', // symbol = 'a'
            0x87, 0x47, // frequencies['a'] = 1863
            b'b', // symbol = 'b'
            0x02, // run length = 2
            0x82, 0xe8, // frequencies['b'] = 744
            0x81, 0x74, // frequencies['c'] = 372
            0x81, 0x74, // frequencies['d'] = 372
            b'r', // symbol = 'r'
            0x82, 0xe8, // frequencies['r'] = 744
            0x00, // EOF
        ];

        let mut symbols = [0; 4096];
        let mut frequencies = [Entry::default(); ALPHABET_SIZE];
        read_tables(&mut &src[..], &mut symbols, &mut frequencies)?;

        let mut expected_symbols = [0; 4096];
        expected_symbols[0..1863].fill(b'a');
        expected_symbols[1863..2607].fill(b'b');
        expected_symbols[2607..2979].fill(b'c');
        expected_symbols[2979..3351].fill(b'd');
        expected_symbols[3351..4096].fill(b'r');

        assert_eq!(symbols, expected_symbols);

        let mut expected_frequencies = [(0, 0); ALPHABET_SIZE];
        expected_frequencies[usize::from(b'a')] = (1863, 0);
        expected_frequencies[usize::from(b'b')] = (744, 1863);
        expected_frequencies[usize::from(b'c')] = (372, 2607);
        expected_frequencies[usize::from(b'd')] = (372, 2979);
        expected_frequencies[usize::from(b'r')] = (744, 3351);

        assert_eq!(
            frequencies.map(|e| (e.frequency, e.cumulative_frequency)),
            expected_frequencies,
        );

        Ok(())
    }
}
