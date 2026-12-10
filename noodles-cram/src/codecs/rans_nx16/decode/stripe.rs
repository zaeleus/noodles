use std::{
    io::{self, Read},
    num::NonZero,
};

use crate::io::reader::num::{read_u8, read_uint7_as};

pub(super) fn decode(src: &mut &[u8], uncompressed_size: usize) -> io::Result<Vec<u8>> {
    let chunk_count = read_chunk_count(src)?;

    let compressed_sizes = read_compressed_sizes(src, chunk_count)?;
    let uncompressed_sizes = build_uncompressed_sizes(uncompressed_size, chunk_count);

    let chunks: Vec<_> = compressed_sizes
        .into_iter()
        .zip(uncompressed_sizes)
        .map(|(compressed_size, uncompressed_size)| {
            let buf = split_off(src, compressed_size)?;
            let chunk = super::decode(buf, uncompressed_size)?;

            if chunk.len() != uncompressed_size {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "invalid chunk size: expected {uncompressed_size}, got {}",
                        chunk.len()
                    ),
                ));
            }

            Ok(chunk)
        })
        .collect::<io::Result<_>>()?;

    Ok(transpose(&chunks, uncompressed_size))
}

fn read_chunk_count<R>(reader: &mut R) -> io::Result<NonZero<usize>>
where
    R: Read,
{
    read_u8(reader).and_then(|n| {
        NonZero::try_from(usize::from(n)).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

fn read_compressed_sizes<R>(reader: &mut R, chunk_count: NonZero<usize>) -> io::Result<Vec<usize>>
where
    R: Read,
{
    (0..chunk_count.get())
        .map(|_| read_uint7_as(reader))
        .collect()
}

// § 3.6 "Striped rANS Nx16" (2023-03-15): "The uncompressed data length may not necessary be an
// exact multiple of _N_, in which case the latter uncompressed sub-streams may be 1 byte shorter."
fn build_uncompressed_sizes(len: usize, chunk_count: NonZero<usize>) -> Vec<usize> {
    let n = chunk_count.get();

    (0..n)
        .map(|i| {
            // SAFETY: `n` > 0.
            let (q, r) = (len / n, len % n);
            if r > i { q + 1 } else { q }
        })
        .collect()
}

fn transpose<T>(chunks: &[T], uncompressed_size: usize) -> Vec<u8>
where
    T: AsRef<[u8]>,
{
    let mut dst = vec![0; uncompressed_size];

    match chunks {
        [c0, c1, c2, c3] => transpose_4(
            [c0.as_ref(), c1.as_ref(), c2.as_ref(), c3.as_ref()],
            &mut dst,
        ),
        _ => transpose_generic(chunks, &mut dst),
    }

    dst
}

fn transpose_4(chunks: [&[u8]; 4], dst: &mut [u8]) {
    let [c0, c1, c2, c3] = chunks;
    let (dst_chunks, remainder) = dst.as_chunks_mut::<4>();

    for (dst_chunk, (((&s0, &s1), &s2), &s3)) in
        dst_chunks.iter_mut().zip(c0.iter().zip(c1).zip(c2).zip(c3))
    {
        *dst_chunk = [s0, s1, s2, s3];
    }

    let i = dst_chunks.len();

    for (d, chunk) in remainder.iter_mut().zip(chunks) {
        *d = chunk[i];
    }
}

fn transpose_generic<T>(chunks: &[T], dst: &mut [u8])
where
    T: AsRef<[u8]>,
{
    let n = chunks.len();
    let dst_chunk_count = dst.len() / n;
    let (dst_chunks, remainder) = dst.split_at_mut(dst_chunk_count * n);

    for (i, dst_chunk) in dst_chunks.chunks_exact_mut(n).enumerate() {
        for (d, chunk) in dst_chunk.iter_mut().zip(chunks) {
            *d = chunk.as_ref()[i];
        }
    }

    for (d, chunk) in remainder.iter_mut().zip(chunks) {
        *d = chunk.as_ref()[dst_chunk_count];
    }
}

fn split_off<'a>(src: &mut &'a [u8], len: usize) -> io::Result<&'a [u8]> {
    src.split_off(..len)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode_with_invalid_chunk_size() {
        let src = [
            0x02, // chunk count = 2
            0x03, 0x04, // compressed sizes = [3, 4]
            0x20, 0x01, b'n', // flags = CAT, len = 1
            0x20, 0x02, b'n', b'd', // flags = CAT, len = 2
        ];

        assert!(matches!(
            decode(&mut &src[..], 4),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));
    }

    #[test]
    fn test_read_chunk_count() -> io::Result<()> {
        let src = [0x04];
        assert_eq!(
            read_chunk_count(&mut &src[..])?,
            const { NonZero::new(4).unwrap() }
        );

        let src = [];
        assert!(matches!(
            read_chunk_count(&mut &src[..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    #[test]
    fn test_read_compressed_sizes() -> io::Result<()> {
        let src = [0x05, 0x04, 0x04];

        assert_eq!(
            read_compressed_sizes(&mut &src[..], const { NonZero::new(3).unwrap() })?,
            [5, 4, 4]
        );

        Ok(())
    }

    #[test]
    fn test_build_uncompressed_sizes() {
        assert_eq!(
            build_uncompressed_sizes(13, const { NonZero::new(3).unwrap() }),
            [5, 4, 4]
        );
    }

    #[test]
    fn test_transpose() {
        // § 3.6 "Striped rANS Nx16" (2023-03-15)
        let chunks = [&b"abcde"[..], &b"ABCD"[..], &b"1234"[..]];
        assert_eq!(transpose(&chunks, 13), b"aA1bB2cC3dD4e");

        let chunks = [&b"ab"[..], &b"AB"[..]];
        assert_eq!(transpose(&chunks, 4), b"aAbB");

        let chunks = [&b"ab"[..], &b"AB"[..], &b"12"[..], &b"!"[..]];
        assert_eq!(transpose(&chunks, 7), b"aA1!bB2");
    }
}
