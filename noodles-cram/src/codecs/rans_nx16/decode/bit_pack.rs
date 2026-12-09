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

/// Unpacks `N` symbols from the low bits of each byte.
///
/// A byte's symbols are looked up together, in a table of what each of the 256 bytes unpacks to,
/// as in pasta (https://github.com/DylanCosto/pasta).
fn unpack<const N: usize>(src: &[u8], mapping_table: &[u8], dst: &mut [u8]) {
    const BITS: usize = u8::BITS as usize;

    let shift = BITS / N;
    let mask = (1 << shift) - 1;

    // As in htscodecs, a code past the symbols is 0.
    let symbol = |code: usize| mapping_table.get(code).copied().unwrap_or(0);

    let table: [[u8; N]; 256] =
        std::array::from_fn(|b| std::array::from_fn(|i| symbol((b >> (shift * i)) & mask)));

    let (chunks, last_chunk) = dst.as_chunks_mut::<N>();

    for (chunk, &b) in chunks.iter_mut().zip(src) {
        *chunk = table[usize::from(b)];
    }

    if let Some(&b) = src.get(chunks.len()) {
        last_chunk.copy_from_slice(&table[usize::from(b)][..last_chunk.len()]);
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

        let mut dst = [0; 2];
        unpack::<2>(&[0b00100000], b"nodles", &mut dst);
        assert_eq!(&dst, b"nd");

        // A last, partial byte.
        let mut dst = [0; 11];
        unpack::<8>(&[0b10001100, 0b101], b"nd", &mut dst);
        assert_eq!(&dst, b"nnddnnnddnd");

        // Too few bytes leave the rest of the output 0.
        let mut dst = [0; 6];
        unpack::<4>(&[0b11100100], b"ndls", &mut dst);
        assert_eq!(&dst, b"ndls\0\0");
    }
}
