use std::io;

use zlib_rs::{Inflate, InflateFlush, Status};

const HAS_ZLIB_HEADER: bool = false;
const WINDOW_BITS: u8 = 15;

pub(crate) struct Decoder(Inflate);

impl Decoder {
    pub(crate) fn new() -> Self {
        Self(Inflate::new(HAS_ZLIB_HEADER, WINDOW_BITS))
    }

    pub(crate) fn decode(&mut self, src: &[u8], dst: &mut [u8]) -> io::Result<()> {
        self.0.reset(HAS_ZLIB_HEADER);

        let status = self
            .0
            .decompress(src, dst, InflateFlush::Finish)
            .map_err(|_| io::Error::from(io::ErrorKind::InvalidData))?;

        if status != Status::StreamEnd {
            Err(io::Error::from(io::ErrorKind::InvalidData))
        } else if self.0.total_out() != dst.len() as u64 {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "block data size mismatch",
            ))
        } else {
            Ok(())
        }
    }
}
