use std::io;

use super::{count_symbols, write_symbol_count};
use crate::codecs::{
    aac::ALPHABET_SIZE,
    range_coder::{self, Model},
};

const NUL: u8 = 0x00;

pub(super) fn encode(src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut models = vec![Model::<ALPHABET_SIZE>::new(symbol_count); symbol_count.get()];
    let mut encoder = range_coder::Encoder::default();

    let mut prev_sym = NUL;

    for &sym in src {
        models[usize::from(prev_sym)].encode(dst, &mut encoder, sym)?;
        prev_sym = sym;
    }

    encoder.finish(dst)?;

    Ok(())
}
