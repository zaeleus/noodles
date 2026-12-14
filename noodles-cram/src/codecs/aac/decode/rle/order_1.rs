use std::{array, io};

use super::{CHUNK_SIZE, invalid_run_length, read_run_length};
use crate::codecs::{
    aac::{
        ALPHABET_SIZE,
        decode::read_symbol_count,
        rle::{MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, Model},
};

pub(super) fn decode(src: &mut &[u8], mut dst: &mut [u8]) -> io::Result<()> {
    let symbol_count = read_symbol_count(src)?;
    let mut models = vec![Model::<ALPHABET_SIZE, 16>::new(symbol_count); symbol_count.get()];

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| Model::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut decoder = range_coder::Decoder::new(src)?;
    let mut prev_sym = 0;

    while let Some(chunk) = dst.first_chunk_mut::<CHUNK_SIZE>() {
        let sym = models[usize::from(prev_sym)].decode(src, &mut decoder)?;
        *chunk = [sym; CHUNK_SIZE];

        let len = read_run_length(src, &mut decoder, &mut rle_models, sym)?;

        if len <= CHUNK_SIZE {
            dst = &mut dst[len..];
        } else {
            let chunk = dst.split_off_mut(..len).ok_or_else(invalid_run_length)?;
            chunk[CHUNK_SIZE..].fill(sym);
        }

        prev_sym = sym;
    }

    while !dst.is_empty() {
        let sym = models[usize::from(prev_sym)].decode(src, &mut decoder)?;
        let len = read_run_length(src, &mut decoder, &mut rle_models, sym)?;
        let chunk = dst.split_off_mut(..len).ok_or_else(invalid_run_length)?;
        chunk.fill(sym);
        prev_sym = sym;
    }

    Ok(())
}
