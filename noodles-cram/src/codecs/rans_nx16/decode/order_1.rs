use std::io;

use super::{
    order_0, read_alphabet, read_states, split_off, state_cumulative_frequency, state_renormalize,
    state_step,
};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7, read_uint7_as},
};

#[derive(Clone, Copy, Default)]
struct Entry {
    frequency: u16,
    cumulative_frequency: u16,
}

type Entries = [Entry; ALPHABET_SIZE];

struct Context<const TABLE_SIZE: usize> {
    symbols: [u8; TABLE_SIZE],
    entries: Entries,
}

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    let n = read_u8(src)?;
    let bits = u32::from(n >> 4);
    let is_compressed = (n & 0x01) != 0;

    // § 3.1 "Frequency tables" (2025-04-07): "Permitted values are 10 and 12."
    match bits {
        10 => decode_inner::<10, 1024>(src, is_compressed, dst, state_count),
        12 => decode_inner::<12, 4096>(src, is_compressed, dst, state_count),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid normalization bits: expected 10 or 12, got {bits}"),
        )),
    }
}

fn decode_inner<const BITS: u32, const TABLE_SIZE: usize>(
    src: &mut &[u8],
    is_compressed: bool,
    dst: &mut [u8],
    state_count: usize,
) -> io::Result<()> {
    let (context_map, contexts) = read_contexts::<BITS, TABLE_SIZE>(src, is_compressed)?;

    let mut states = read_states(src, state_count)?;
    let mut context_indices = vec![usize::from(context_map[0]); state_count];

    let chunk_size = dst.len() / state_count;

    for i in 0..chunk_size {
        for (j, (state, context_index)) in states.iter_mut().zip(&mut context_indices).enumerate() {
            let ctx = &contexts[*context_index];

            let f = state_cumulative_frequency(*state, BITS);
            let sym = ctx.symbols[f as usize];

            dst[j * chunk_size + i] = sym;

            let l = usize::from(sym);
            let entry = ctx.entries[l];

            let offset = (f as u16) - entry.cumulative_frequency;
            *state = state_step(*state, entry.frequency, offset, BITS);

            *state = state_renormalize(*state, src)?;

            *context_index = usize::from(context_map[l]);
        }
    }

    let last_chunk = &mut dst[chunk_size * state_count..];
    let mut state = *states.last().unwrap();
    let mut context_index = *context_indices.last().unwrap();

    for d in last_chunk {
        let ctx = &contexts[context_index];
        let f = state_cumulative_frequency(state, BITS);
        let sym = ctx.symbols[f as usize];

        *d = sym;

        let l = usize::from(sym);
        let entry = ctx.entries[l];

        let offset = (f as u16) - entry.cumulative_frequency;
        state = state_step(state, entry.frequency, offset, BITS);

        state = state_renormalize(state, src)?;

        context_index = usize::from(context_map[l]);
    }

    Ok(())
}

fn read_contexts<const BITS: u32, const TABLE_SIZE: usize>(
    src: &mut &[u8],
    is_compressed: bool,
) -> io::Result<([u16; ALPHABET_SIZE], Vec<Context<TABLE_SIZE>>)> {
    const STATE_COUNT: usize = 4;

    if is_compressed {
        let uncompressed_size = read_uint7_as(src)?;
        let compressed_size = read_uint7_as(src)?;
        let mut compressed_data = split_off(src, compressed_size)?;
        let mut dst = vec![0; uncompressed_size];
        order_0::decode(&mut compressed_data, &mut dst, STATE_COUNT)?;
        read_contexts_inner::<BITS, TABLE_SIZE>(&mut &dst[..])
    } else {
        read_contexts_inner::<BITS, TABLE_SIZE>(src)
    }
}

fn read_contexts_inner<const BITS: u32, const TABLE_SIZE: usize>(
    src: &mut &[u8],
) -> io::Result<([u16; ALPHABET_SIZE], Vec<Context<TABLE_SIZE>>)> {
    let alphabet = read_alphabet(src)?;

    let mut context_map = [u16::MAX; ALPHABET_SIZE];
    let mut contexts = Vec::new();

    for (sym, &is_present) in alphabet.iter().enumerate() {
        if !is_present {
            continue;
        }

        let mut frequencies = [0; ALPHABET_SIZE];

        let mut iter = alphabet.iter().zip(&mut frequencies).filter(|(b, _)| **b);

        while let Some((_, f)) = iter.next() {
            *f = read_uint7(src)?;

            if *f == 0 {
                let n = read_u8(src).map(usize::from)?;
                for _ in iter.by_ref().take(n) {}
            }
        }

        order_0::normalize_frequencies(&mut frequencies, BITS);

        if let Some(ctx) = build_context::<TABLE_SIZE>(&frequencies)? {
            context_map[sym] = contexts.len() as u16;
            contexts.push(ctx);
        }
    }

    Ok((context_map, contexts))
}

fn build_context<const TABLE_SIZE: usize>(
    frequencies: &[u32; ALPHABET_SIZE],
) -> io::Result<Option<Context<TABLE_SIZE>>> {
    let mut ctx = Context {
        symbols: [0; TABLE_SIZE],
        entries: [Entry::default(); ALPHABET_SIZE],
    };

    let mut start: usize = 0;

    for (sym, &frequency) in (0..=u8::MAX).zip(frequencies) {
        if frequency == 0 {
            continue;
        }

        let f =
            u16::try_from(frequency).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        let len = usize::from(f);

        let end = start
            .checked_add(len)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid frequency table"))?;

        if end > ctx.symbols.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid frequency table",
            ));
        }

        ctx.symbols[start..end].fill(sym);

        ctx.entries[usize::from(sym)] = Entry {
            frequency: f,
            cumulative_frequency: start as u16,
        };

        start = end;
    }

    if start == 0 {
        Ok(None)
    } else if start == ctx.symbols.len() {
        Ok(Some(ctx))
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid frequency table",
        ))
    }
}
