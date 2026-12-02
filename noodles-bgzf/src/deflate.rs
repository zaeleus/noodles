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

#[cfg(feature = "libdeflate")]
pub(crate) struct Encoder(libdeflater::Compressor);

#[cfg(feature = "libdeflate")]
impl Encoder {
    pub(crate) fn new(compression_level: libdeflater::CompressionLvl) -> Self {
        Self(libdeflater::Compressor::new(compression_level))
    }

    pub(crate) fn encode(&mut self, src: &[u8], dst: &mut Vec<u8>) -> io::Result<u32> {
        let max_len = self.0.deflate_compress_bound(src.len());
        dst.resize(max_len, 0);

        let len = self
            .0
            .deflate_compress(src, dst)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

        dst.truncate(len);

        Ok(crc32(src))
    }
}

#[cfg(not(feature = "libdeflate"))]
pub(crate) struct Encoder(zlib_rs::Deflate);

#[cfg(not(feature = "libdeflate"))]
impl Encoder {
    pub(crate) fn new(compression_level: i32) -> Self {
        const HAS_ZLIB_HEADER: bool = false;
        const WINDOW_BITS: u8 = 15;

        Self(zlib_rs::Deflate::new(
            compression_level,
            HAS_ZLIB_HEADER,
            WINDOW_BITS,
        ))
    }

    pub(crate) fn encode(&mut self, src: &[u8], dst: &mut Vec<u8>) -> io::Result<u32> {
        use zlib_rs::{Deflate, compress_bound};

        use crate::io::writer::{COMPRESSION_LEVEL_0_OVERHEAD, MAX_BUF_SIZE};

        const COMPRESSION_LEVEL_0: i32 = 0;
        const HAS_ZLIB_HEADER: bool = false;
        const WINDOW_BITS: u8 = 15;
        const MAX_COMPRESSED_SIZE: usize = MAX_BUF_SIZE + COMPRESSION_LEVEL_0_OVERHEAD;

        let max_len = compress_bound(src.len());
        dst.resize(max_len, 0);

        self.0.reset();
        let mut compressed_size = compress(&mut self.0, src, dst)?;

        if compressed_size > MAX_COMPRESSED_SIZE {
            let mut encoder = Deflate::new(COMPRESSION_LEVEL_0, HAS_ZLIB_HEADER, WINDOW_BITS);
            compressed_size = compress(&mut encoder, src, dst)?;
        }

        dst.truncate(compressed_size);

        Ok(crc32(src))
    }
}

#[cfg(not(feature = "libdeflate"))]
fn compress(encoder: &mut zlib_rs::Deflate, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
    use zlib_rs::{DeflateFlush, Status};

    let status = encoder
        .compress(src, dst, DeflateFlush::Finish)
        .map_err(|_| io::Error::from(io::ErrorKind::InvalidInput))?;

    if status == Status::StreamEnd {
        Ok(encoder.total_out() as usize)
    } else {
        Err(io::Error::from(io::ErrorKind::InvalidInput))
    }
}

#[cfg(not(feature = "libdeflate"))]
pub(crate) fn crc32(src: &[u8]) -> u32 {
    crc32fast::hash(src)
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
