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

const CHUNK_SIZE: usize = 16;

pub(super) fn decode(src: &mut &[u8], flags: Flags, dst: &mut [u8]) -> io::Result<()> {
    if flags.order() == 0 {
        order_0::decode(src, dst)
    } else {
        order_1::decode(src, dst)
    }
}

fn read_run_length(
    src: &mut &[u8],
    decoder: &mut range_coder::Decoder,
    rle_models: &mut [Model<{ MODEL_SYMBOL_COUNT.get() }>; MODEL_COUNT],
    sym: u8,
) -> io::Result<usize> {
    let mut rle_model = &mut rle_models[usize::from(sym)];

    let mut n = rle_model.decode(src, decoder).map(usize::from)?;
    let mut len = n + 1;

    rle_model = &mut rle_models[INITIAL_CONTEXT];

    while n == CONTINUE {
        n = rle_model.decode(src, decoder).map(usize::from)?;
        len += n;
        rle_model = &mut rle_models[CONTINUE_CONTEXT];
    }

    Ok(len)
}

fn invalid_run_length() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid run length")
}
