use std::{array, io};

use crate::codecs::{
    aac::{
        ALPHABET_SIZE,
        encode::{count_symbols, write_symbol_count},
        rle::{CONTINUE, CONTINUE_CONTEXT, INITIAL_CONTEXT, MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, Model},
};

const NUL: u8 = 0x00;

pub(super) fn encode(src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut models = vec![Model::<ALPHABET_SIZE>::new(symbol_count); symbol_count.get()];

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| Model::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut encoder = range_coder::Encoder::default();

    let mut iter = src.iter().peekable();
    let mut prev_sym = NUL;

    while let Some(&sym) = iter.next() {
        models[usize::from(prev_sym)].encode(dst, &mut encoder, sym)?;

        let mut len = 0;

        while let Some(&&s) = iter.peek()
            && s == sym
        {
            len += 1;
            iter.next();
        }

        let mut rle_model = &mut rle_models[usize::from(sym)];

        let mut n = len.min(CONTINUE);
        // SAFETY: `n <= CONTINUE`.
        rle_model.encode(dst, &mut encoder, n as u8)?;
        len -= n;
        rle_model = &mut rle_models[INITIAL_CONTEXT];

        while n == CONTINUE {
            n = len.min(CONTINUE);
            // SAFETY: `n <= CONTINUE`.
            rle_model.encode(dst, &mut encoder, n as u8)?;
            len -= n;
            rle_model = &mut rle_models[CONTINUE_CONTEXT];
        }

        prev_sym = sym;
    }

    encoder.finish(dst)?;

    Ok(())
}
