use std::io;

use zlib_rs::{Deflate, DeflateFlush, Status, compress_bound};

use crate::io::writer::{COMPRESSION_LEVEL_0_OVERHEAD, MAX_BUF_SIZE};

const COMPRESSION_LEVEL_0: i32 = 0;
const HAS_ZLIB_HEADER: bool = false;
const WINDOW_BITS: u8 = 15;
const MAX_COMPRESSED_SIZE: usize = MAX_BUF_SIZE + COMPRESSION_LEVEL_0_OVERHEAD;

pub(crate) struct Encoder(Deflate);

impl Encoder {
    pub(crate) fn new(compression_level: i32) -> Self {
        Self(Deflate::new(
            compression_level,
            HAS_ZLIB_HEADER,
            WINDOW_BITS,
        ))
    }

    pub(crate) fn encode(&mut self, src: &[u8], dst: &mut Vec<u8>) -> io::Result<u32> {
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

fn compress(encoder: &mut Deflate, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
    let status = encoder
        .compress(src, dst, DeflateFlush::Finish)
        .map_err(|_| io::Error::from(io::ErrorKind::InvalidInput))?;

    if status == Status::StreamEnd {
        Ok(encoder.total_out() as usize)
    } else {
        Err(io::Error::from(io::ErrorKind::InvalidInput))
    }
}

pub(crate) fn crc32(src: &[u8]) -> u32 {
    crc32fast::hash(src)
}
