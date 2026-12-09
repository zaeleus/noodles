mod context;

use std::io;

pub use self::context::{Context, read_context};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7_as},
};

/// The longest run written as one block of this many bytes, where there is room for it. What it
/// writes past the run is written over by what follows.
const BLOCK_LEN: usize = 32;

/// Expands the runs of `src`.
///
/// A symbol without a run is written as a run of 1, and a 1-byte run length is taken or left
/// without a branch, so that the loop branches on little that the data decides. This is taken
/// from pasta (https://github.com/DylanCosto/pasta).
pub fn decode(src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    let mut context_src = &ctx.src[..];

    let rle_alphabet = read_rle_alphabet(&mut context_src)?;

    let mut dst = vec![0; ctx.len];
    let mut i = 0;

    for &sym in src {
        let Some(rest) = dst.get_mut(i..).filter(|rest| !rest.is_empty()) else {
            break;
        };

        let has_run = rle_alphabet[usize::from(sym)];

        let run_len = match context_src.first() {
            Some(&n) if n < 0x80 => {
                let k = usize::from(has_run);
                context_src = &context_src[k..];
                usize::from(n) * k
            }
            _ if has_run => read_uint7_as(&mut context_src)?,
            _ => 0,
        };

        let len = run_len.saturating_add(1);

        match rest.first_chunk_mut::<BLOCK_LEN>() {
            Some(block) if len <= BLOCK_LEN => *block = [sym; BLOCK_LEN],
            _ => {
                let n = len.min(rest.len());
                rest[..n].fill(sym);
            }
        }

        i = i.saturating_add(len);
    }

    if i < dst.len() {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    Ok(dst)
}

fn read_rle_alphabet(src: &mut &[u8]) -> io::Result<[bool; ALPHABET_SIZE]> {
    let mut alphabet = [false; ALPHABET_SIZE];

    let symbol_count = {
        let n = read_u8(src).map(usize::from)?;
        if n == 0 { ALPHABET_SIZE } else { n }
    };

    for _ in 0..symbol_count {
        let sym = read_u8(src)?;
        alphabet[usize::from(sym)] = true;
    }

    Ok(alphabet)
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        fn t(src: &[u8], run_lens: &[u8], len: usize) -> io::Result<Vec<u8>> {
            // The run-length alphabet is {'n', 'o'}.
            let mut context_src = vec![0x02, b'n', b'o'];
            context_src.extend(run_lens);

            let ctx = Context {
                src: Cow::from(context_src),
                len,
            };

            decode(src, &ctx)
        }

        assert_eq!(t(b"ndls", &[0x02], 6)?, b"nnndls");

        // A run longer than a block, with a 2-byte run length.
        let mut expected = vec![b'n'; 201];
        expected.extend(b"ols");
        assert_eq!(t(b"nols", &[0x81, 0x48, 0x00], 204)?, expected);

        // A run past the end is cut short.
        assert_eq!(t(b"no", &[0x00, 0x05], 3)?, b"noo");

        // Too few symbols or run lengths.
        assert!(t(b"nd", &[0x00], 3).is_err_and(|e| e.kind() == io::ErrorKind::UnexpectedEof));
        assert!(t(b"nd", &[], 2).is_err());

        Ok(())
    }
}
