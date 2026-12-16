//! rANS 4x8 codec.

mod decode;
mod encode;
mod order;

pub use self::order::Order;
pub(crate) use self::{decode::decode, encode::Encoder};

// § 2.2 "rANS entropy encoding" (2025-04-07)
const ALPHABET_SIZE: usize = 256; // b
const STATE_COUNT: usize = 4; // |R|
const LOWER_BOUND: u32 = 1 << 23; // L

const NORMALIZATION_BITS: u32 = 12;

#[cfg(test)]
mod tests {
    use std::io;

    use super::*;

    #[test]
    fn test_self() -> io::Result<()> {
        let srcs: &[&[u8]] = &[b"", &b"noodles".repeat(33)];
        let options = [Order::Zero, Order::One];
        let mut encoder = Encoder::default();

        for &src in srcs {
            for order in options {
                let compressed_data = encoder.encode(order, src)?;
                let uncompressed_data = decode(compressed_data)?;
                assert_eq!(uncompressed_data, src);
            }
        }

        Ok(())
    }
}
