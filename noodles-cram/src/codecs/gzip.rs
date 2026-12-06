use std::io;

use flate2::Compression;

#[cfg(feature = "libdeflate")]
pub fn decode(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    use libdeflater::Decompressor;

    let mut decoder = Decompressor::new();

    decoder
        .gzip_decompress(src, dst)
        .map(|_| ())
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

#[cfg(not(feature = "libdeflate"))]
pub fn decode(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    use std::io::Read;

    use flate2::bufread::GzDecoder;

    let mut decoder = GzDecoder::new(src);
    decoder.read_exact(dst)
}

pub fn encode(compression_level: Compression, src: &[u8]) -> io::Result<Vec<u8>> {
    let mut encoder = Encoder::default();
    encoder.encode(compression_level, src).map(Vec::from)
}

#[cfg(feature = "libdeflate")]
const COMPRESSION_LEVEL_COUNT: usize = 13;

#[cfg(feature = "libdeflate")]
#[derive(Default)]
pub(crate) struct Encoder {
    encoders: [Option<libdeflater::Compressor>; COMPRESSION_LEVEL_COUNT],
    buf: Vec<u8>,
}

#[cfg(feature = "libdeflate")]
impl Encoder {
    pub(crate) fn encode(
        &mut self,
        compression_level: Compression,
        src: &[u8],
    ) -> io::Result<&[u8]> {
        use libdeflater::{CompressionLvl, Compressor};

        let raw_level = i32::try_from(compression_level.level())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

        let lvl = CompressionLvl::new(raw_level).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid libdeflate compression level",
            )
        })?;

        let level = usize::try_from(raw_level).unwrap();
        let encoder = self.encoders[level].get_or_insert_with(|| Compressor::new(lvl));

        let max_len = encoder.gzip_compress_bound(src.len());

        if self.buf.len() < max_len {
            self.buf.resize(max_len, 0);
        }

        let len = encoder
            .gzip_compress(src, &mut self.buf[..max_len])
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

        Ok(&self.buf[..len])
    }
}

#[cfg(not(feature = "libdeflate"))]
#[derive(Default)]
pub(crate) struct Encoder {
    buf: Vec<u8>,
}

#[cfg(not(feature = "libdeflate"))]
impl Encoder {
    pub(crate) fn encode(
        &mut self,
        compression_level: Compression,
        src: &[u8],
    ) -> io::Result<&[u8]> {
        use std::io::Write;

        use flate2::write::GzEncoder;

        self.buf.clear();

        let mut encoder = GzEncoder::new(&mut self.buf, compression_level);
        encoder.write_all(src)?;
        encoder.finish()?;

        Ok(&self.buf)
    }
}
