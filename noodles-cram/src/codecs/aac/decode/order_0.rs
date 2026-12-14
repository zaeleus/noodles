use std::io;

use super::read_symbol_count;
use crate::codecs::{
    aac::ALPHABET_SIZE,
    range_coder::{self, Model},
};

pub(super) fn decode(src: &mut &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = read_symbol_count(src)?;
    let mut model = Model::<ALPHABET_SIZE, 16>::new(symbol_count);

    let mut decoder = range_coder::Decoder::new(src)?;

    for b in dst {
        *b = model.decode(src, &mut decoder)?;
    }

    Ok(())
}
