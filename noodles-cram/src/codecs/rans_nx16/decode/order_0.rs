use std::{io, slice};

use super::{
    read_alphabet, read_states, state_cumulative_frequency, state_renormalize, state_step,
    states_renormalize,
};
use crate::{codecs::rans_nx16::ALPHABET_SIZE, io::reader::num::read_uint7};

const NORMALIZATION_BITS: u32 = 12;
const TABLE_SIZE: usize = 1 << NORMALIZATION_BITS;

#[derive(Clone, Copy, Default)]
struct Entry {
    frequency: u16,
    offset: u16,
}

type Symbols = [u8; TABLE_SIZE];
type Entries = [Entry; TABLE_SIZE];

pub fn decode<const N: usize>(src: &mut &[u8], dst: &mut [u8]) -> io::Result<()> {
    let frequencies = read_frequencies(src)?;

    let mut symbols = [0; TABLE_SIZE];
    let mut entries = [Entry::default(); TABLE_SIZE];
    build_tables(&frequencies, &mut symbols, &mut entries)?;

    let mut states = read_states::<N>(src)?;
    let (chunks, remainder) = dst.as_chunks_mut::<N>();
    let mut iter = chunks.iter_mut();

    *src = decode_chunks::<N>(src, &symbols, &entries, &mut states, &mut iter);

    for chunk in iter.map(|chunk| chunk.as_mut_slice()).chain([remainder]) {
        for (d, state) in chunk.iter_mut().zip(&mut states) {
            let f = state_cumulative_frequency(*state, NORMALIZATION_BITS);
            let i = usize::from(f);

            *d = symbols[i];

            let entry = entries[i];
            *state = state_step(*state, entry.frequency, entry.offset, NORMALIZATION_BITS);
            *state = state_renormalize(*state, src)?;
        }
    }

    Ok(())
}

pub fn normalize_frequencies(frequencies: &mut [u32; ALPHABET_SIZE], bits: u32) {
    let mut sum: u32 = frequencies.iter().sum();

    if sum == 0 || sum == (1 << bits) {
        return;
    }

    let mut shift = 0;

    while sum < (1 << bits) {
        sum *= 2;
        shift += 1;
    }

    for f in frequencies {
        *f <<= shift;
    }
}

fn read_frequencies(src: &mut &[u8]) -> io::Result<[u32; ALPHABET_SIZE]> {
    let alphabet = read_alphabet(src)?;

    let mut frequencies = [0; ALPHABET_SIZE];

    for (i, frequency) in alphabet.iter().zip(&mut frequencies) {
        if *i {
            *frequency = read_uint7(src)?;
        }
    }

    normalize_frequencies(&mut frequencies, NORMALIZATION_BITS);

    Ok(frequencies)
}

fn build_tables(
    frequencies: &[u32; ALPHABET_SIZE],
    symbols: &mut Symbols,
    entries: &mut Entries,
) -> io::Result<()> {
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

        if end > symbols.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid frequency table",
            ));
        }

        symbols[start..end].fill(sym);

        for (i, dst) in entries[start..end].iter_mut().enumerate() {
            *dst = Entry {
                frequency: f,
                offset: i as u16,
            };
        }

        start = end;
    }

    if start != symbols.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid frequency table",
        ));
    }

    Ok(())
}

fn decode_chunks<'a, const N: usize>(
    mut src: &'a [u8],
    symbols: &Symbols,
    entries: &Entries,
    states: &mut [u32; N],
    iter: &mut slice::IterMut<'_, [u8; N]>,
) -> &'a [u8] {
    while let Some(buf) = src.as_chunks::<2>().0.first_chunk::<N>() {
        let Some(chunk) = iter.next() else {
            break;
        };

        let mut i = 0;

        for (dst_chunk, state_chunk) in chunk
            .as_chunks_mut::<4>()
            .0
            .iter_mut()
            .zip(states.as_chunks_mut::<4>().0)
        {
            for (d, state) in dst_chunk.iter_mut().zip(state_chunk.iter_mut()) {
                let f = state_cumulative_frequency(*state, NORMALIZATION_BITS);
                let j = usize::from(f);

                *d = symbols[j];

                let entry = entries[j];
                *state = state_step(*state, entry.frequency, entry.offset, NORMALIZATION_BITS);
            }

            let src_chunk = buf[i..].first_chunk::<4>().unwrap();
            i += states_renormalize(state_chunk, src_chunk);
        }

        src = &src[i * size_of::<u16>()..];
    }

    src
}
