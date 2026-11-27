use std::io;

use super::{Symbols, read_states, state_cumulative_frequency, state_renormalize};
use crate::{
    codecs::rans_4x8::{ALPHABET_SIZE, LOWER_BOUND, STATE_COUNT},
    io::reader::num::{read_itf8_as, read_u8},
};

#[derive(Clone, Copy, Default)]
struct Frequency {
    frequency: u16,
    cumulative_frequency: u16,
}

type Frequencies = [Frequency; ALPHABET_SIZE]; // (F, C)

struct Context {
    frequencies: Frequencies,
    symbols: [u8; 4096],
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
            let ctx = &contexts[*i];

            let f = state_cumulative_frequency(*state);
            let sym = ctx.symbols[usize::from(f)];

            *d = sym;

            let j = usize::from(sym);
            let entry = ctx.frequencies[j];
            *state = state_step(*state, entry.frequency, entry.cumulative_frequency);

            *i = usize::from(context_map[j]);
        }

        states_renormalize(&mut states, &mut src)?;
    }

    let mut state = states[3];
    let mut i = context_indices[3];

    for d in chunk_4 {
        let ctx = &contexts[i];

        let f = state_cumulative_frequency(state);
        let sym = ctx.symbols[usize::from(f)];

        *d = sym;

        let j = usize::from(sym);
        let entry = ctx.frequencies[j];
        state = state_step(state, entry.frequency, entry.cumulative_frequency);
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

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            for _ in 0..len {
                read_context(src, sym, &mut context_map, &mut contexts)?;
                sym += 1;
            }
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
            frequencies: [Frequency::default(); ALPHABET_SIZE],
            symbols: [0; 4096],
        });

        contexts.last_mut().unwrap()
    };

    read_frequencies(src, &mut ctx.frequencies)?;
    fill_tables(&mut ctx.frequencies, &mut ctx.symbols)?;

    Ok(())
}

fn read_frequencies(src: &mut &[u8], frequencies: &mut Frequencies) -> io::Result<()> {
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

fn fill_tables(frequencies: &mut Frequencies, symbols: &mut Symbols) -> io::Result<()> {
    let mut cumulative_frequency = 0;

    for (sym, entry) in frequencies.iter_mut().enumerate() {
        entry.cumulative_frequency = cumulative_frequency as u16;

        if entry.frequency != 0 {
            let next_cumulative_frequency = cumulative_frequency + usize::from(entry.frequency);

            if next_cumulative_frequency > symbols.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid frequency table",
                ));
            }

            let range = cumulative_frequency..next_cumulative_frequency;
            let dst = &mut symbols[range];
            dst.fill(sym as u8);
            cumulative_frequency = next_cumulative_frequency;
        }
    }

    if cumulative_frequency == 4095 {
        symbols[4095] = symbols[4094];
    }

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

fn state_step(s: u32, f: u16, g: u16) -> u32 {
    u32::from(f) * (s >> 12) + (s & 0x0fff) - u32::from(g)
}

fn states_renormalize(states: &mut [u32; STATE_COUNT], src: &mut &[u8]) -> io::Result<()> {
    if let Some(buf) = src.first_chunk::<8>() {
        let mut i = 0;

        for state in states.iter_mut() {
            let next_state = (*state << 8) | u32::from(buf[i]);
            let n = usize::from(*state < LOWER_BOUND);
            *state = [*state, next_state][n];
            i += n;

            if *state < LOWER_BOUND {
                *state = (*state << 8) | u32::from(buf[i]);
                i += 1;

                if *state < LOWER_BOUND {
                    *src = &src[i..];
                    return states_renormalize_generic(states, src);
                }
            }
        }

        *src = &src[i..];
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
            b'a', //   symbols[1] = 'a'
            0x04, //     frequencies['\0']['a'] = 4
            0x00, // }
            b'a', // symbols[0] = 'a' {
            b'a', //   symbols[1] = 'a'
            0x03, //     frequencies['a']['a'] = 3
            b'b', //   symbols[1] = 'b'
            0x02, //     run length = 2
            0x08, //     frequencies['a']['b'] = 8
            0x04, //     frequencies['a']['c'] = 4
            0x05, //     frequencies['a']['d'] = 5
            0x00, // }
            b'b', // symbols[0] = 'b' {
            0x02, //   run length = 2
            b'r', //   symbols[1] = 'r'
            0x08, //     frequencies['b']['r'] = 8
            0x00, // }
            //    // symbols[0] = 'c' {
            b'a', //   symbols[1] = 'a'
            0x04, //     frequencies['c']['a'] = 4
            0x00, // }
            //    // symbols[0] = 'd' {
            b'a', //   symbols[1] = 'a'
            0x04, //     frequencies['d']['a'] = 4
            0x00, // }
            b'r', // symbols[0] = 'r' {
            b'a', //   symbols[1] = 'a'
            0x08, //     frequencies['r']['a'] = 8
            0x00, // }
            0x00, // EOF
        ];

        let (context_map, contexts) = read_contexts(&mut &src[..])?;

        let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

        for (i, &j) in context_map.iter().enumerate() {
            if let Some(ctx) = contexts.get(usize::from(j)) {
                frequencies[i] = ctx.frequencies.map(|e| e.frequency);
            }
        }

        let mut expected = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
        expected[usize::from(NUL)][usize::from(b'a')] = 4;
        expected[usize::from(b'a')][usize::from(b'a')] = 3;
        expected[usize::from(b'a')][usize::from(b'b')] = 8;
        expected[usize::from(b'a')][usize::from(b'c')] = 4;
        expected[usize::from(b'a')][usize::from(b'd')] = 5;
        expected[usize::from(b'b')][usize::from(b'r')] = 8;
        expected[usize::from(b'c')][usize::from(b'a')] = 4;
        expected[usize::from(b'd')][usize::from(b'a')] = 4;
        expected[usize::from(b'r')][usize::from(b'a')] = 8;

        assert_eq!(frequencies, expected);

        Ok(())
    }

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
    fn test_fill_tables() -> io::Result<()> {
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

        let mut symbols = [0; 4096];
        fill_tables(&mut frequencies, &mut symbols)?;

        let mut expected = [0; ALPHABET_SIZE];
        expected[..usize::from(b'b')].fill(0);
        expected[usize::from(b'b')..usize::from(b'c')].fill(5);
        expected[usize::from(b'c')..usize::from(b'd')].fill(7);
        expected[usize::from(b'd')..usize::from(b'e')].fill(8);
        expected[usize::from(b'e')..usize::from(b's')].fill(9);
        expected[usize::from(b's')..].fill(11);

        assert_eq!(frequencies.map(|e| e.cumulative_frequency), expected);

        Ok(())
    }
}
