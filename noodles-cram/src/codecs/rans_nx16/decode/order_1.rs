use std::{array, io};

use super::{
    normalization_shift, order_0, read_alphabet, read_states, split_off,
    state_cumulative_frequency, state_renormalize, state_step, states_renormalize,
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

pub fn decode<const N: usize>(src: &mut &[u8], dst: &mut [u8]) -> io::Result<()> {
    let n = read_u8(src)?;
    let bits = u32::from(n >> 4);
    let is_compressed = (n & 0x01) != 0;

    // § 3.1 "Frequency tables" (2025-04-07): "Permitted values are 10 and 12."
    match bits {
        10 => decode_inner::<N, 10, 1024>(src, is_compressed, dst),
        12 => decode_inner::<N, 12, 4096>(src, is_compressed, dst),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid normalization bits: expected 10 or 12, got {bits}"),
        )),
    }
}

fn decode_inner<const N: usize, const BITS: u32, const TABLE_SIZE: usize>(
    src: &mut &[u8],
    is_compressed: bool,
    dst: &mut [u8],
) -> io::Result<()> {
    let (context_map, contexts) = read_contexts::<BITS, TABLE_SIZE>(src, is_compressed)?;

    let mut states = read_states::<N>(src)?;
    let mut context_indices = [usize::from(context_map[0]); N];

    let chunk_size = dst.len() / N;
    let (mut chunks, last_chunk) = split_chunks::<N>(dst);

    let (rest, i) = decode_chunks::<N, BITS, TABLE_SIZE>(
        src,
        &context_map,
        &contexts,
        &mut states,
        &mut context_indices,
        &mut chunks,
        chunk_size,
    )
    .ok_or_else(invalid_context)?;

    *src = rest;

    for i in i..chunk_size {
        for ((chunk, state), context_index) in
            chunks.iter_mut().zip(&mut states).zip(&mut context_indices)
        {
            let ctx = &contexts.get(*context_index).ok_or_else(invalid_context)?;

            let f = state_cumulative_frequency(*state, BITS);
            let sym = ctx.symbols[usize::from(f)];

            chunk[i] = sym;

            let l = usize::from(sym);
            let entry = ctx.entries[l];

            let offset = f - entry.cumulative_frequency;
            *state = state_step(*state, entry.frequency, offset, BITS);

            *state = state_renormalize(*state, src)?;

            *context_index = usize::from(context_map[l]);
        }
    }

    let mut state = *states.last().unwrap();
    let mut context_index = *context_indices.last().unwrap();

    for d in last_chunk {
        let ctx = &contexts.get(context_index).ok_or_else(invalid_context)?;
        let f = state_cumulative_frequency(state, BITS);
        let sym = ctx.symbols[usize::from(f)];

        *d = sym;

        let l = usize::from(sym);
        let entry = ctx.entries[l];

        let offset = f - entry.cumulative_frequency;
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
        order_0::decode::<STATE_COUNT>(&mut compressed_data, &mut dst)?;
        read_contexts_inner::<BITS, TABLE_SIZE>(&mut &dst[..])
    } else {
        read_contexts_inner::<BITS, TABLE_SIZE>(src)
    }
}

fn read_contexts_inner<const BITS: u32, const TABLE_SIZE: usize>(
    src: &mut &[u8],
) -> io::Result<([u16; ALPHABET_SIZE], Vec<Context<TABLE_SIZE>>)> {
    let mut buf = [0; ALPHABET_SIZE];
    let alphabet = read_alphabet(src, &mut buf)?;

    let mut context_map = [u16::MAX; ALPHABET_SIZE];
    let mut contexts = Vec::with_capacity(alphabet.len());

    let mut frequencies = [(0, 0); ALPHABET_SIZE];

    for &sym in alphabet {
        let mut len = 0;
        let mut sum = 0;
        let mut i = 0;

        while let Some(&s) = alphabet.get(i) {
            let f = read_uint7(src)?;

            if f == 0 {
                let n = read_u8(src).map(usize::from)?;
                i += n;
            } else {
                let f =
                    u16::try_from(f).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
                frequencies[len] = (s, f);
                len += 1;
                sum += u32::from(f);
            }

            i += 1;
        }

        if sum == 0 {
            continue;
        }

        let shift = normalization_shift(sum, BITS)?;

        context_map[usize::from(sym)] = contexts.len() as u16;

        // TODO: Use `Vec::push_mut` when MSRV >= 1.95.0.
        contexts.push(Context {
            symbols: [0; TABLE_SIZE],
            entries: [Entry::default(); ALPHABET_SIZE],
        });

        let ctx = contexts.last_mut().unwrap();
        build_context(&frequencies[..len], shift, ctx);
    }

    Ok((context_map, contexts))
}

fn build_context<const TABLE_SIZE: usize>(
    frequencies: &[(u8, u16)],
    shift: u32,
    ctx: &mut Context<TABLE_SIZE>,
) {
    let mut start: usize = 0;

    for &(sym, frequency) in frequencies {
        let f = frequency << shift;
        let end = start + usize::from(f);

        ctx.symbols[start..end].fill(sym);

        ctx.entries[usize::from(sym)] = Entry {
            frequency: f,
            cumulative_frequency: start as u16,
        };

        start = end;
    }
}

fn decode_chunks<'a, const N: usize, const BITS: u32, const TABLE_SIZE: usize>(
    mut src: &'a [u8],
    context_map: &[u16; ALPHABET_SIZE],
    contexts: &[Context<TABLE_SIZE>],
    states: &mut [u32; N],
    context_indices: &mut [usize; N],
    chunks: &mut [&mut [u8]; N],
    chunk_size: usize,
) -> Option<(&'a [u8], usize)> {
    let mut i = 0;

    while i < chunk_size {
        let Some(buf) = src.as_chunks::<2>().0.first_chunk::<N>() else {
            break;
        };

        let mut j = 0;

        for ((dst_chunk, state_chunk), context_index_chunk) in chunks
            .as_chunks_mut::<4>()
            .0
            .iter_mut()
            .zip(states.as_chunks_mut::<4>().0)
            .zip(context_indices.as_chunks_mut::<4>().0)
        {
            for ((chunk, state), context_index) in dst_chunk
                .iter_mut()
                .zip(state_chunk.iter_mut())
                .zip(context_index_chunk.iter_mut())
            {
                let ctx = contexts.get(*context_index)?;

                let f = state_cumulative_frequency(*state, BITS);
                let sym = ctx.symbols[usize::from(f)];

                chunk[i] = sym;

                let l = usize::from(sym);
                let entry = ctx.entries[l];

                let offset = f - entry.cumulative_frequency;
                *state = state_step(*state, entry.frequency, offset, BITS);

                *context_index = usize::from(context_map[l]);
            }

            let src_chunk = buf[j..].first_chunk::<4>().unwrap();
            j += states_renormalize(state_chunk, src_chunk);
        }

        src = &src[j * size_of::<u16>()..];
        i += 1;
    }

    Some((src, i))
}

fn split_chunks<const N: usize>(mut dst: &mut [u8]) -> ([&mut [u8]; N], &mut [u8]) {
    let chunk_size = dst.len() / N;
    let chunks = array::from_fn(|_| dst.split_off_mut(..chunk_size).unwrap());
    (chunks, dst)
}

fn invalid_context() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid context")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode_with_invalid_context() {
        let src = [
            0xa0, // (bits, is_compressed) = (10, false)
            b'n', 0x00, // alphabet = ['n']
            0x01, // context 'n'
            0x00, 0x80, 0x00, 0x00, // states[0]
            0x00, 0x80, 0x00, 0x00, // states[1]
            0x00, 0x80, 0x00, 0x00, // states[2]
            0x00, 0x80, 0x00, 0x00, // states[3]
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut dst = [0; 4];
        assert!(matches!(
            decode::<4>(&mut &src[..], &mut dst),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));
    }

    #[test]
    fn test_split_chunks() {
        let mut buf = *b"noodles";
        let (chunks, remainder) = split_chunks::<4>(&mut buf);
        assert_eq!(chunks, [&b"n"[..], &b"o"[..], &b"o"[..], &b"d"[..]]);
        assert_eq!(remainder, b"les");

        let mut buf = *b"ndls";
        let (chunks, remainder) = split_chunks::<2>(&mut buf);
        assert_eq!(chunks, [&b"nd"[..], &b"ls"[..]]);
        assert!(remainder.is_empty());

        let mut buf = *b"nd";
        let (chunks, remainder) = split_chunks::<4>(&mut buf);
        assert_eq!(chunks, [&b""[..], &b""[..], &b""[..], &b""[..]]);
        assert_eq!(remainder, b"nd");
    }
}
