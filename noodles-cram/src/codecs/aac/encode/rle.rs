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
    if len < CONTINUE {
        // SAFETY: `len < CONTINUE`.
        rle_models[usize::from(sym)].encode(dst, encoder, len as u8)?;
        return Ok(());
    }

    // SAFETY: `CONTINUE <= u8::MAX`.
    rle_models[usize::from(sym)].encode(dst, encoder, CONTINUE as u8)?;
    len -= CONTINUE;

    let mut rle_model = &mut rle_models[INITIAL_CONTEXT];

    loop {
        let n = len.min(CONTINUE);

        // SAFETY: `n <= CONTINUE`.
        rle_model.encode(dst, encoder, n as u8)?;

        if n < CONTINUE {
            break;
        }

        len -= CONTINUE;
        rle_model = &mut rle_models[CONTINUE_CONTEXT];
    }

    Ok(())
}

fn count_run(src: &[u8], sym: u8) -> usize {
    src.iter().position(|&s| s != sym).unwrap_or(src.len())
}
