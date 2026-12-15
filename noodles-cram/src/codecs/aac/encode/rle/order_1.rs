use std::{array, io};

use super::{count_run, write_run_length};
use crate::codecs::{
    aac::{
        ALPHABET_SIZE,
        encode::{count_symbols, write_symbol_count},
        rle::{MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, Model},
};

const NUL: u8 = 0x00;

pub(super) fn encode(mut src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut models = vec![Model::<ALPHABET_SIZE>::new(symbol_count); symbol_count.get()];

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| Model::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut encoder = range_coder::Encoder::default();

    let mut prev_sym = NUL;

    while let Some(&sym) = src.split_off_first() {
        models[usize::from(prev_sym)].encode(dst, &mut encoder, sym)?;

        if src.first() == Some(&sym) {
            let len = count_run(src, sym);
            write_run_length(dst, &mut encoder, &mut rle_models, sym, len)?;
            src = &src[len..];
        } else {
            rle_models[usize::from(sym)].encode(dst, &mut encoder, 0)?;
        }

        prev_sym = sym;
    }

    encoder.finish(dst)?;

    Ok(())
}
