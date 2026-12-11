mod context;

use std::io;

pub use self::context::{Context, read_context};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7_as},
};

pub fn decode(mut src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    const CHUNK_SIZE: usize = 16;

    let mut context_src = &ctx.src[..];

    let mut rle_alphabet = [0; ALPHABET_SIZE];
    read_rle_alphabet(&mut context_src, &mut rle_alphabet)?;

    let mut dst = vec![0; ctx.len];
    let mut buf = &mut dst[..];

    while let Some(chunk) = buf.first_chunk_mut::<CHUNK_SIZE>() {
        let sym = read_u8(&mut src)?;
        *chunk = [sym; CHUNK_SIZE];

        let mask = rle_alphabet[usize::from(sym)];
        let len = read_run_length(&mut context_src, mask)?;

        if len <= CHUNK_SIZE {
            buf = &mut buf[len..];
        } else {
            let chunk = buf.split_off_mut(..len).ok_or_else(invalid_run_length)?;
            chunk[CHUNK_SIZE..].fill(sym);
        }
    }

    while !buf.is_empty() {
        let sym = read_u8(&mut src)?;
        let mask = rle_alphabet[usize::from(sym)];
        let len = read_run_length(&mut context_src, mask)?;
        let chunk = buf.split_off_mut(..len).ok_or_else(invalid_run_length)?;
        chunk.fill(sym);
    }

    Ok(dst)
}

fn read_rle_alphabet(src: &mut &[u8], dst: &mut [u8; ALPHABET_SIZE]) -> io::Result<()> {
    let symbol_count = {
        let n = read_u8(src).map(usize::from)?;
        if n == 0 { ALPHABET_SIZE } else { n }
    };

    for _ in 0..symbol_count {
        let sym = read_u8(src)?;
        dst[usize::from(sym)] = u8::MAX;
    }

    Ok(())
}

fn read_run_length(src: &mut &[u8], mask: u8) -> io::Result<usize> {
    if let Some(&n) = src.first()
        && n < 0x80
    {
        *src = &src[usize::from(mask & 1)..];
        Ok(usize::from(n & mask) + 1)
    } else if mask != 0 {
        read_uint7_as(src).and_then(|n: usize| n.checked_add(1).ok_or_else(invalid_run_length))
    } else {
        Ok(1)
    }
}

fn invalid_run_length() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid run length")
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        let ctx = Context {
            src: Cow::from(&[
                0x01, b'o', // rle_alphabet = ['o']
                0x07, // len = 8
                0x14, // len = 21
                0x02, // len = 3
            ]),
            len: 36,
        };

        assert_eq!(
            decode(b"nodolos", &ctx)?,
            b"noooooooodooooooooooooooooooooolooos"
        );

        for len in [16, 4] {
            let ctx = Context {
                src: Cow::from(&[
                    0x01, b'o', // rle_alphabet = ['o']
                    0x14, // len = 21
                ]),
                len,
            };

            assert!(matches!(
                decode(b"o", &ctx),
                Err(e) if e.kind() == io::ErrorKind::InvalidData
            ));
        }

        Ok(())
    }

    #[test]
    fn test_read_rle_alphabet() -> io::Result<()> {
        let src = [0x02, b'n', b'o'];
        let mut dst = [0; ALPHABET_SIZE];
        read_rle_alphabet(&mut &src[..], &mut dst)?;
        assert_eq!(dst[usize::from(b'n')], u8::MAX);
        assert_eq!(dst[usize::from(b'o')], u8::MAX);
        assert_eq!(dst[usize::from(b'd')], 0);

        let mut src = vec![0x00];
        src.extend(0..=u8::MAX);
        let mut dst = [0; ALPHABET_SIZE];
        read_rle_alphabet(&mut &src[..], &mut dst)?;
        assert_eq!(dst, [u8::MAX; ALPHABET_SIZE]);

        let mut dst = [0; ALPHABET_SIZE];
        assert!(matches!(
            read_rle_alphabet(&mut &[0x02, b'n'][..], &mut dst),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    #[test]
    fn test_read_run_length() -> io::Result<()> {
        assert_eq!(read_run_length(&mut &[][..], 0)?, 1);

        assert_eq!(read_run_length(&mut &[0x08][..], 0)?, 1);
        assert_eq!(read_run_length(&mut &[0x08][..], u8::MAX)?, 9);

        assert_eq!(read_run_length(&mut &[0x81, 0x00][..], 0)?, 1);
        assert_eq!(read_run_length(&mut &[0x81, 0x00][..], u8::MAX)?, 129);

        assert!(matches!(
            read_run_length(&mut &[][..], u8::MAX),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
