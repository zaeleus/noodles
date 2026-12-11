mod context;

use std::io;

pub use self::context::{Context, read_context};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7_as},
};

pub fn decode(mut src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    let mut context_src = &ctx.src[..];

    let mut rle_alphabet = [false; ALPHABET_SIZE];
    read_rle_alphabet(&mut context_src, &mut rle_alphabet)?;

    let mut dst = vec![0; ctx.len];
    let mut buf = &mut dst[..];

    while !buf.is_empty() {
        let Some(&sym) = src.split_off_first() else {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        };

        let is_rle = rle_alphabet[usize::from(sym)];

        if let Some(chunk) = buf.first_chunk_mut::<16>()
            && let Some(&n) = context_src.first()
        {
            let m = usize::from(is_rle);
            let len = m * usize::from(n) + 1;

            if len <= 16 {
                *chunk = [sym; 16];
                buf = &mut buf[len..];
                context_src = &context_src[m..];
                continue;
            }
        }

        let len = if is_rle {
            read_uint7_as(&mut context_src).and_then(|n: usize| {
                n.checked_add(1)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid run length"))
            })?
        } else {
            1
        };

        let chunk = buf
            .split_off_mut(..len)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid run length"))?;

        chunk.fill(sym);
    }

    Ok(dst)
}

fn read_rle_alphabet(src: &mut &[u8], dst: &mut [bool; ALPHABET_SIZE]) -> io::Result<()> {
    let symbol_count = {
        let n = read_u8(src).map(usize::from)?;
        if n == 0 { ALPHABET_SIZE } else { n }
    };

    for _ in 0..symbol_count {
        let sym = read_u8(src)?;
        dst[usize::from(sym)] = true;
    }

    Ok(())
}
