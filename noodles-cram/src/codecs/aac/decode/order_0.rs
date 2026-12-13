use std::io;

use super::read_symbol_count;
use crate::codecs::range_coder::{self, ArrayModel};

pub(super) fn decode(src: &mut &[u8], dst: &mut Vec<u8>) -> io::Result<()> {
    let symbol_count = read_symbol_count(src)?;
    let mut model = ArrayModel::<256>::new(symbol_count);

    let mut decoder = range_coder::Decoder::new(src)?;

    for b in dst {
        *b = model.decode(src, &mut decoder)?;
    }

    Ok(())
}
