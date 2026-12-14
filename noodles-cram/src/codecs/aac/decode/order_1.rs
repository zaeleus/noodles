use std::io;

use super::read_symbol_count;
use crate::codecs::{
    aac::ALPHABET_SIZE,
    range_coder::{self, Model},
};

pub(super) fn decode(src: &mut &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = read_symbol_count(src)?;
    let mut models = vec![Model::<ALPHABET_SIZE, 16>::new(symbol_count); symbol_count.get()];

    let mut decoder = range_coder::Decoder::new(src)?;

    let mut prev_sym = 0;

    for d in dst {
        *d = models[usize::from(prev_sym)].decode(src, &mut decoder)?;
        prev_sym = *d;
    }

    Ok(())
}
