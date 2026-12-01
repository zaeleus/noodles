use std::io;

#[cfg(feature = "libdeflate")]
pub(crate) struct Decoder(libdeflater::Decompressor);

#[cfg(feature = "libdeflate")]
impl Decoder {
    pub(crate) fn new() -> Self {
        Self(libdeflater::Decompressor::new())
    }

    pub(crate) fn decode(&mut self, src: &[u8], dst: &mut [u8]) -> io::Result<()> {
        self.0
            .deflate_decompress(src, dst)
            .map(|_| ())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }
}

#[cfg(not(feature = "libdeflate"))]
pub(crate) struct Decoder(zlib_rs::Inflate);

#[cfg(not(feature = "libdeflate"))]
impl Decoder {
    pub(crate) fn new() -> Self {
        const HAS_ZLIB_HEADER: bool = false;
        const WINDOW_BITS: u8 = 15;

        Self(zlib_rs::Inflate::new(HAS_ZLIB_HEADER, WINDOW_BITS))
    }

    pub(crate) fn decode(&mut self, src: &[u8], dst: &mut [u8]) -> io::Result<()> {
        use zlib_rs::{InflateFlush, Status};

        const HAS_ZLIB_HEADER: bool = false;

        self.0.reset(HAS_ZLIB_HEADER);

        let status = self
            .0
            .decompress(src, dst, InflateFlush::Finish)
            .map_err(|_| io::Error::from(io::ErrorKind::InvalidData))?;

        if status == Status::StreamEnd {
            Ok(())
        } else {
            Err(io::Error::from(io::ErrorKind::InvalidData))
        }
    }
}

impl Default for Decoder {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(feature = "libdeflate")]
pub(crate) fn encode(
    src: &[u8],
    compression_level: libdeflater::CompressionLvl,
    dst: &mut Vec<u8>,
) -> io::Result<u32> {
    use libdeflater::Compressor;

    let mut encoder = Compressor::new(compression_level);

    let max_len = encoder.deflate_compress_bound(src.len());
    dst.resize(max_len, 0);

    let len = encoder
        .deflate_compress(src, dst)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    dst.truncate(len);

    Ok(crc32(src))
}

#[cfg(not(feature = "libdeflate"))]
pub(crate) fn encode(src: &[u8], compression_level: i32, dst: &mut Vec<u8>) -> io::Result<u32> {
    use zlib_rs::{Deflate, DeflateFlush, Status, compress_bound};

    use crate::io::writer::{COMPRESSION_LEVEL_0_OVERHEAD, MAX_BUF_SIZE};

    const COMPRESSION_LEVEL_0: i32 = 0;
    const HAS_ZLIB_HEADER: bool = false;
    const WINDOW_BITS: u8 = 15;
    const MAX_COMPRESSED_SIZE: usize = MAX_BUF_SIZE + COMPRESSION_LEVEL_0_OVERHEAD;

    let max_len = compress_bound(src.len());
    dst.resize(max_len, 0);

    for level in [compression_level, COMPRESSION_LEVEL_0] {
        let mut encoder = Deflate::new(level, HAS_ZLIB_HEADER, WINDOW_BITS);

        let status = encoder
            .compress(src, dst, DeflateFlush::Finish)
            .map_err(|_| io::Error::from(io::ErrorKind::InvalidInput))?;

        if status == Status::StreamEnd {
            let compressed_size = encoder.total_out() as usize;

            if compressed_size > MAX_COMPRESSED_SIZE {
                continue;
            }

            dst.truncate(compressed_size);

            return Ok(crc32(src));
        } else {
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }
    }

    // When `src.len() <= MAX_BUF_SIZE`, the output is guaranteed to be <= `MAX_COMPRESSED_SIZE`.
    unreachable!();
}

#[cfg(not(feature = "libdeflate"))]
pub(crate) fn crc32(src: &[u8]) -> u32 {
    const START: u32 = 0;

    zlib_rs::crc32::crc32(START, src)
}

#[cfg(feature = "libdeflate")]
pub(crate) fn crc32(src: &[u8]) -> u32 {
    let mut crc = libdeflater::Crc::new();
    crc.update(src);
    crc.sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_crc32() {
        assert_eq!(crc32(b""), 0x00000000);
        assert_eq!(crc32(b"noodles"), 0x802a58a1);
    }
}
