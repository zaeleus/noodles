use std::{array, io};

use super::read_run_length;
use crate::codecs::{
    aac::{
        decode::read_symbol_count,
        rle::{MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, Model},
};

pub(super) fn decode(src: &mut &[u8], dst: &mut [u8]) -> io::Result<()> {
    let symbol_count = read_symbol_count(src)?;
    let mut model = Model::<256>::new(symbol_count);

    let mut rle_models: [_; MODEL_COUNT] =
        array::from_fn(|_| Model::<{ MODEL_SYMBOL_COUNT.get() }>::new(MODEL_SYMBOL_COUNT));

    let mut decoder = range_coder::Decoder::new(src)?;

    let mut iter = dst.iter_mut();

    while let Some(d) = iter.next() {
        let sym = model.decode(src, &mut decoder)?;

        *d = sym;

        let len = read_run_length(src, &mut decoder, &mut rle_models, sym)?;

        for e in iter.by_ref().take(len) {
            *e = sym;
        }
    }

    Ok(())
}
