mod context;

use std::io;

use self::context::Context;
pub use self::context::read_context;

pub fn decode(src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    let mapping_table = ctx.mapping_table;

    let mut dst = vec![0; ctx.uncompressed_size];

    match ctx.symbol_count.get() {
        1 => dst.fill(mapping_table[0]),
        2 => unpack::<8>(src, mapping_table, &mut dst),
        3..=4 => unpack::<4>(src, mapping_table, &mut dst),
        5..=16 => unpack::<2>(src, mapping_table, &mut dst),
        n => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("expected bit pack symbol count to be <= 16, got {n}"),
            ));
        }
    }

    Ok(dst)
}

fn unpack<const N: usize>(src: &[u8], mapping_table: &[u8], dst: &mut [u8]) {
    const BITS: usize = u8::BITS as usize;

    let shift = BITS / N;
    let mask = (1 << shift) - 1;

    let mut symbols = [0; 16];
    symbols[..mapping_table.len()].copy_from_slice(mapping_table);

    let (chunks, remainder) = dst.as_chunks_mut::<N>();

    for (mut s, chunk) in src.iter().copied().zip(chunks.iter_mut()) {
        for d in chunk {
            *d = symbols[usize::from(s & mask)];
            s >>= shift;
        }
    }

    if !remainder.is_empty()
        && let Some(mut s) = src.get(chunks.len()).copied()
    {
        for d in remainder {
            *d = symbols[usize::from(s & mask)];
            s >>= shift;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_unpack() {
        let mut dst = [0; 4];
        unpack::<8>(&[0b00001100], b"nd", &mut dst);
        assert_eq!(&dst, b"nndd");

        let mut dst = [0; 4];
        unpack::<4>(&[0b11100100], b"ndls", &mut dst);
        assert_eq!(&dst, b"ndls");

        let mut dst = [0; 6];
        unpack::<4>(&[0b11100100, 0b00000100], b"ndls", &mut dst);
        assert_eq!(&dst, b"ndlsnd");

        let mut dst = [0; 2];
        unpack::<2>(&[0b00100000], b"nodles", &mut dst);
        assert_eq!(&dst, b"nd");
    }
}
