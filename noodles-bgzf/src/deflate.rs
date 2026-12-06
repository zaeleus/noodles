mod decoder;
mod encoder;

pub(crate) use self::{decoder::Decoder, encoder::Encoder};

#[cfg(feature = "libdeflate")]
pub(crate) use self::encoder::libdeflate::crc32;

#[cfg(not(feature = "libdeflate"))]
pub(crate) use self::encoder::zlib_rs::crc32;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_crc32() {
        assert_eq!(crc32(b""), 0x00000000);
        assert_eq!(crc32(b"noodles"), 0x802a58a1);
    }
}
