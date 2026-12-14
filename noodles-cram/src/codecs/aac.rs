//! Adaptive arithmetic coder.

mod decode;
mod encode;
mod flags;
mod rle;

pub use self::flags::Flags;
pub(crate) use self::{decode::decode, encode::encode};

const ALPHABET_SIZE: usize = 256;

#[cfg(test)]
mod tests {
    use std::io;

    use super::*;

    #[test]
    fn test_self() -> io::Result<()> {
        let srcs: &[&[u8]] = &[
            b"",
            b"ndl",
            &[b'n'; 32],
            &b"noodles".repeat(33),
            &(0..=u8::MAX).collect::<Vec<_>>(),
        ];

        let options = [
            Flags::empty(),
            Flags::ORDER,
            Flags::EXT,
            Flags::STRIPE,
            Flags::STRIPE | Flags::NO_SIZE,
            Flags::NO_SIZE,
            Flags::CAT,
            Flags::RLE,
            Flags::ORDER | Flags::RLE,
            Flags::PACK,
            Flags::PACK | Flags::ORDER,
            Flags::PACK | Flags::EXT,
            Flags::PACK | Flags::NO_SIZE,
            Flags::PACK | Flags::CAT,
            Flags::PACK | Flags::RLE,
            Flags::PACK | Flags::ORDER | Flags::RLE,
        ];

        for &src in srcs {
            for flags in options {
                let compressed_data = encode(flags, src)?;
                let uncompressed_data = decode(&compressed_data, src.len())?;
                assert_eq!(uncompressed_data, src);
            }
        }

        Ok(())
    }
}
