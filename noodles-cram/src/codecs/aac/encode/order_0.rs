use std::io;

use super::{count_symbols, write_symbol_count};
use crate::codecs::{
    aac::ALPHABET_SIZE,
    range_coder::{self, Model},
};

pub(super) fn encode(src: &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = count_symbols(src);
    write_symbol_count(dst, symbol_count)?;

    let mut model = Model::<ALPHABET_SIZE>::new(symbol_count);
    let mut encoder = range_coder::Encoder::default();

    for &sym in src {
        model.encode(dst, &mut encoder, sym)?;
    }

    encoder.finish(dst)?;

    Ok(())
}
