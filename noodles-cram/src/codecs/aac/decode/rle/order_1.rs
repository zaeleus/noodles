use std::{array, io};

use crate::codecs::{
    aac::{
        decode::read_symbol_count,
        rle::{CONTINUE, CONTINUE_CONTEXT, INITIAL_CONTEXT, MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, ArrayModel},
};

pub(super) fn decode(src: &mut &[u8], dst: &mut [u8]) -> io::Result<()> {
    let symbol_count = read_symbol_count(src)?;
    let mut models = vec![ArrayModel::<256>::new(symbol_count); symbol_count.get()];

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| ArrayModel::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut decoder = range_coder::Decoder::new(src)?;

    let mut iter = dst.iter_mut();
    let mut prev_sym = 0;

    while let Some(d) = iter.next() {
        let sym = models[usize::from(prev_sym)].decode(src, &mut decoder)?;

        *d = sym;

        let mut rle_model = &mut rle_models[usize::from(sym)];

        let mut n = rle_model.decode(src, &mut decoder).map(usize::from)?;
        let mut len = n;

        rle_model = &mut rle_models[INITIAL_CONTEXT];

        while n == CONTINUE {
            n = rle_model.decode(src, &mut decoder).map(usize::from)?;
            len += n;
            rle_model = &mut rle_models[CONTINUE_CONTEXT];
        }

        for e in iter.by_ref().take(len) {
            *e = sym;
        }

        prev_sym = sym;
    }

    Ok(())
}
