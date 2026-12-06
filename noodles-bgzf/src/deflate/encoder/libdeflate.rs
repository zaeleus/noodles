use std::io;

use libdeflater::{CompressionLvl, Compressor, Crc};

pub(crate) struct Encoder(Compressor);

impl Encoder {
    pub(crate) fn new(compression_level: CompressionLvl) -> Self {
        Self(Compressor::new(compression_level))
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

pub(crate) fn crc32(src: &[u8]) -> u32 {
    let mut crc = Crc::new();
    crc.update(src);
    crc.sum()
}
