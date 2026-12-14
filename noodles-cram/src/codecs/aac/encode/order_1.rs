use std::io;

use super::{count_symbols, write_symbol_count};
use crate::codecs::{
    aac::ALPHABET_SIZE,
    range_coder::{self, Model},
};

const CONTEXT_SIZE: usize = 2;
const NUL: u8 = 0x00;

pub(super) fn encode(src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut models = vec![Model::<ALPHABET_SIZE>::new(symbol_count); symbol_count.get()];
    let mut encoder = range_coder::Encoder::default();

    models[usize::from(NUL)].encode(dst, &mut encoder, src[0])?;

    for syms in src.windows(CONTEXT_SIZE) {
        let (prev_sym, sym) = (usize::from(syms[0]), syms[1]);
        models[prev_sym].encode(dst, &mut encoder, sym)?;
    }

    encoder.finish(dst)?;

    Ok(())
}
