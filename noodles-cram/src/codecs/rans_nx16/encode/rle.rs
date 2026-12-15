pub mod context;

use std::io;

pub use self::context::{Context, build_context, write_context};
use crate::io::writer::num::write_uint7;

pub fn encode(mut src: &[u8], ctx: &mut Context) -> io::Result<Vec<u8>> {
    let mut dst = Vec::with_capacity(src.len());
    ctx.dst.reserve(src.len() / 2);

    while let Some(&sym) = src.split_off_first() {
        write_u8(&mut dst, sym);

        if ctx.alphabet[usize::from(sym)] {
            let len = if src.first() == Some(&sym) {
                src.iter().position(|&s| s != sym).unwrap_or(src.len())
            } else {
                0
            };

            let n =
                u32::try_from(len).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
            write_uint7(&mut ctx.dst, n)?;

            src = &src[len..];
        }
    }

    Ok(dst)
}

fn write_u8(dst: &mut Vec<u8>, n: u8) {
    dst.push(n);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode() -> Result<(), Box<dyn std::error::Error>> {
        let src = b"nnndlllllss";
        let mut ctx = build_context(src)?;
        let buf = encode(src, &mut ctx)?;

        assert_eq!(buf, [b'n', b'd', b'l', b's', b's']);

        assert_eq!(
            ctx.dst,
            [
                0x02, // symbol count
                b'l', b'n', // alphabet
                0x02, 0x04, // run-lengths
            ]
        );

        Ok(())
    }
}
