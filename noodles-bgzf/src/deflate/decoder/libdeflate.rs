use std::io;

use libdeflater::Decompressor;

pub(crate) struct Decoder(Decompressor);

impl Decoder {
    pub(crate) fn new() -> Self {
        Self(Decompressor::new())
    }

    pub(crate) fn decode(&mut self, src: &[u8], dst: &mut [u8]) -> io::Result<()> {
        let n = self
            .0
            .deflate_decompress(src, dst)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        if n == dst.len() {
            Ok(())
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "block data size mismatch",
            ))
        }
    }
}
