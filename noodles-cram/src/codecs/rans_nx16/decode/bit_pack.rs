mod context;

use std::{array, io};

use self::context::Context;
pub use self::context::read_context;

pub fn decode(src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    let mapping_table = ctx.mapping_table;

    if let [sym] = mapping_table {
        return Ok(vec![*sym; ctx.uncompressed_size]);
    }

    let mut dst = vec![0; ctx.uncompressed_size];

    match mapping_table.len() {
        2 => unpack::<8>(src, mapping_table, &mut dst)?,
        3..=4 => unpack::<4>(src, mapping_table, &mut dst)?,
        5..=16 => unpack::<2>(src, mapping_table, &mut dst)?,
        _ => unreachable!(),
    }

    Ok(dst)
}

fn unpack<const N: usize>(src: &[u8], mapping_table: &[u8], dst: &mut [u8]) -> io::Result<()> {
    if src.len() < dst.len().div_ceil(N) {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    let table = build_lookup_table::<N>(mapping_table);

    let (chunks, remainder) = dst.as_chunks_mut::<N>();

    for (&s, chunk) in src.iter().zip(chunks.iter_mut()) {
        *chunk = table[usize::from(s)];
    }

    if !remainder.is_empty() {
        let s = src[chunks.len()];
        let chunk = table[usize::from(s)];
        remainder.copy_from_slice(&chunk[..remainder.len()]);
    }

    Ok(())
}

fn build_lookup_table<const N: usize>(mapping_table: &[u8]) -> [[u8; N]; 256] {
    const BITS: usize = u8::BITS as usize;

    let shift = BITS / N;
    let mask = (1 << shift) - 1;

    let mut symbols = [0; 16];
    symbols[..mapping_table.len()].copy_from_slice(mapping_table);

    array::from_fn(|i| {
        let mut s = i as u8;

        array::from_fn(|_| {
            let sym = symbols[usize::from(s & mask)];
            s >>= shift;
            sym
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_unpack() -> io::Result<()> {
        let mut dst = [0; 4];
        unpack::<8>(&[0b00001100], b"nd", &mut dst)?;
        assert_eq!(&dst, b"nndd");

        let mut dst = [0; 4];
        unpack::<4>(&[0b11100100], b"ndls", &mut dst)?;
        assert_eq!(&dst, b"ndls");

        let mut dst = [0; 6];
        unpack::<4>(&[0b11100100, 0b00000100], b"ndls", &mut dst)?;
        assert_eq!(&dst, b"ndlsnd");

        let mut dst = [0; 2];
        unpack::<2>(&[0b00100000], b"nodles", &mut dst)?;
        assert_eq!(&dst, b"nd");

        let mut dst = [0; 6];
        assert!(matches!(
            unpack::<4>(&[0b11100100], b"ndls", &mut dst),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
