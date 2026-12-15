pub mod context;

pub use self::context::{Context, build_context, write_context};
use crate::codecs::rans_nx16::ALPHABET_SIZE;

pub fn encode(src: &[u8], ctx: &Context) -> Vec<u8> {
    let mapping_table = &ctx.mapping_table;

    match ctx.symbol_count.get() {
        1 => Vec::new(),
        2 => pack::<8>(src, mapping_table),
        3..=4 => pack::<4>(src, mapping_table),
        5..=16 => pack::<2>(src, mapping_table),
        _ => unreachable!(),
    }
}

fn pack<const N: usize>(src: &[u8], mapping_table: &[u8; ALPHABET_SIZE]) -> Vec<u8> {
    let compressed_size = src.len().div_ceil(N);
    let mut dst = Vec::with_capacity(compressed_size);

    let (chunks, remainder) = src.as_chunks::<N>();

    dst.extend(
        chunks
            .iter()
            .map(|chunk| pack_chunk::<N>(chunk, mapping_table)),
    );

    if !remainder.is_empty() {
        dst.push(pack_chunk::<N>(remainder, mapping_table));
    }

    dst
}

fn pack_chunk<const N: usize>(chunk: &[u8], mapping_table: &[u8; ALPHABET_SIZE]) -> u8 {
    const BITS: usize = u8::BITS as usize;

    let bit_width = const { BITS / N };

    let mut b = 0;

    for (i, &sym) in chunk.iter().enumerate() {
        b |= mapping_table[usize::from(sym)] << (bit_width * i);
    }

    b
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pack_8() {
        let src = *b"nndd";

        let mut mapping_table = [0; ALPHABET_SIZE];
        mapping_table[usize::from(b'n')] = 0;
        mapping_table[usize::from(b'd')] = 1;

        assert_eq!(pack::<8>(&src, &mapping_table), [0b00001100]);
    }

    #[test]
    fn test_pack_4() {
        let src = *b"ndls";

        let mut mapping_table = [0; ALPHABET_SIZE];
        mapping_table[usize::from(b'n')] = 0;
        mapping_table[usize::from(b'd')] = 1;
        mapping_table[usize::from(b'l')] = 2;
        mapping_table[usize::from(b's')] = 3;

        assert_eq!(pack::<4>(&src, &mapping_table), [0b11100100]);
    }

    #[test]
    fn test_pack_2() {
        let src = *b"nd";

        let mut mapping_table = [0; ALPHABET_SIZE];
        mapping_table[usize::from(b'n')] = 0;
        mapping_table[usize::from(b'o')] = 1;
        mapping_table[usize::from(b'd')] = 2;
        mapping_table[usize::from(b'l')] = 3;
        mapping_table[usize::from(b's')] = 4;

        assert_eq!(pack::<2>(&src, &mapping_table), [0b00100000]);
    }
}
