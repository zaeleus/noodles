mod order_0;
mod order_1;

use std::io;

use crate::codecs::{
    aac::{
        Flags,
        rle::{CONTINUE, CONTINUE_CONTEXT, INITIAL_CONTEXT, MODEL_COUNT, MODEL_SYMBOL_COUNT},
    },
    range_coder::{self, Model},
};

pub(super) fn encode(src: &[u8], flags: Flags, dst: &mut Vec<u8>) -> io::Result<()> {
    if flags.order() == 0 {
        order_0::encode(src, dst)
    } else {
        order_1::encode(src, dst)
    }
}

fn write_run_length(
    dst: &mut Vec<u8>,
    encoder: &mut range_coder::Encoder,
    rle_models: &mut [Model<{ MODEL_SYMBOL_COUNT.get() }>; MODEL_COUNT],
    sym: u8,
    mut len: usize,
) -> io::Result<()> {
    let mut rle_model = &mut rle_models[usize::from(sym)];

    let mut n = len.min(CONTINUE);
    // SAFETY: `n <= CONTINUE`.
    rle_model.encode(dst, encoder, n as u8)?;
    len -= n;
    rle_model = &mut rle_models[INITIAL_CONTEXT];

    while n == CONTINUE {
        n = len.min(CONTINUE);
        // SAFETY: `n <= CONTINUE`.
        rle_model.encode(dst, encoder, n as u8)?;
        len -= n;
        rle_model = &mut rle_models[CONTINUE_CONTEXT];
    }

    Ok(())
}
