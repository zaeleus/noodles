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

pub(super) fn encode(src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut model = Model::<ALPHABET_SIZE>::new(symbol_count);

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| Model::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut encoder = range_coder::Encoder::default();

    let mut iter = src.iter().peekable();

    while let Some(&sym) = iter.next() {
        model.encode(dst, &mut encoder, sym)?;

        let mut len = 0;

        while let Some(&&s) = iter.peek()
            && s == sym
        {
            len += 1;
            iter.next();
        }

        write_run_length(dst, &mut encoder, &mut rle_models, sym, len)?;
    }

    encoder.finish(dst)?;

    Ok(())
}
