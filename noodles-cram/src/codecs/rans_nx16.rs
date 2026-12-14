//! rANS Nx16 codec.

pub(crate) mod decode;
pub(crate) mod encode;
mod flags;

pub use self::flags::Flags;
pub(crate) use self::{decode::decode, encode::encode};

const ALPHABET_SIZE: usize = 256;

// § 3 "rANS Nx16" (2025-04-07): "The lower-bound and initial encoder state _L_ is [...] 0x8000."
const LOWER_BOUND: u32 = 0x8000;

#[cfg(test)]
mod tests {
    use std::io;

    use super::*;

    #[test]
    fn test_self() -> io::Result<()> {
        let srcs: &[&[u8]] = &[
            b"",
            b"ndl",
            b"nnnn",
            b"noodles",
            &b"nd".repeat(33),
            &b"ndls".repeat(33),
            &b"noodles".repeat(33),
            &(0..=u8::MAX).collect::<Vec<_>>(),
        ];

        let options = [
            Flags::empty(),
            Flags::ORDER,
            Flags::N32,
            Flags::ORDER | Flags::N32,
            Flags::STRIPE,
            Flags::STRIPE | Flags::NO_SIZE,
            Flags::NO_SIZE,
            Flags::CAT,
            Flags::RLE,
            Flags::ORDER | Flags::RLE,
            Flags::N32 | Flags::RLE,
            Flags::ORDER | Flags::N32 | Flags::RLE,
            Flags::PACK,
            Flags::PACK | Flags::ORDER,
            Flags::PACK | Flags::N32,
            Flags::PACK | Flags::ORDER | Flags::N32,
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
