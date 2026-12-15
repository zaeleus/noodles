use std::{array, io};

use super::write_run_length;
use crate::codecs::{
    aac::{
        ALPHABET_SIZE,
        encode::{count_symbols, write_symbol_count},
        rle::{MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, Model},
};

pub(super) fn encode(mut src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut model = Model::<ALPHABET_SIZE>::new(symbol_count);

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| Model::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut encoder = range_coder::Encoder::default();

    while let Some(&sym) = src.split_off_first() {
        model.encode(dst, &mut encoder, sym)?;

        if src.first() == Some(&sym) {
            let len = src.iter().position(|&s| s != sym).unwrap_or(src.len());
            write_run_length(dst, &mut encoder, &mut rle_models, sym, len)?;
            src = &src[len..];
        } else {
            rle_models[usize::from(sym)].encode(dst, &mut encoder, 0)?;
        }
    }

    encoder.finish(dst)?;

    Ok(())
}
