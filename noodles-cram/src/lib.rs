//! **noodles-cram** handles the reading and writing of the CRAM format.

#[cfg(feature = "async")]
pub mod r#async;

pub mod codecs;
pub mod container;
pub mod crai;
pub mod file_definition;
pub mod fs;
pub mod io;
pub mod record;

use md5::{Digest, Md5};

pub use self::{file_definition::FileDefinition, record::Record};

const MAGIC_NUMBER: [u8; 4] = *b"CRAM";
const MD5_OUTPUT_SIZE: usize = 16;

// _Sequence Alignment/Map Format Specification_ (2021-06-03) § 1.3.2 "Reference MD5 calculation"
fn calculate_normalized_sequence_digest(sequence: &[u8]) -> [u8; MD5_OUTPUT_SIZE] {
    const MD5_BLOCK_SIZE: usize = 64;
    const CHUNK_SIZE: usize = 64 * MD5_BLOCK_SIZE;

    let mut hasher = Md5::new();
    let mut buf = [0; CHUNK_SIZE];

    for chunk in sequence.chunks(CHUNK_SIZE) {
        let (mut min, mut max) = (u8::MAX, u8::MIN);

        // "All lowercase characters are converted to uppercase."
        for (&s, d) in chunk.iter().zip(&mut buf) {
            min = min.min(s);
            max = max.max(s);
            *d = s.to_ascii_uppercase();
        }

        let dst = if min.is_ascii_graphic() && max.is_ascii_graphic() {
            &buf[..chunk.len()]
        } else {
            // "All characters outside of the inclusive range 33 ('!') to 126 ('~') are stripped
            // out."
            let mut n = 0;

            for &b in chunk {
                if b.is_ascii_graphic() {
                    buf[n] = b.to_ascii_uppercase();
                    n += 1;
                }
            }

            &buf[..n]
        };

        hasher.update(dst);
    }

    hasher.finalize().into()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_calculate_normalized_sequence_digest() {
        assert_eq!(
            calculate_normalized_sequence_digest(b"ACGT"),
            [
                0xf1, 0xf8, 0xf4, 0xbf, 0x41, 0x3b, 0x16, 0xad, 0x13, 0x57, 0x22, 0xaa, 0x45, 0x91,
                0x04, 0x3e
            ]
        );

        assert_eq!(
            calculate_normalized_sequence_digest(b" AC\tgt\n"),
            [
                0xf1, 0xf8, 0xf4, 0xbf, 0x41, 0x3b, 0x16, 0xad, 0x13, 0x57, 0x22, 0xaa, 0x45, 0x91,
                0x04, 0x3e
            ]
        );

        // _Sequence Alignment/Map Format Specification_ (2024-11-06) § 1.3.2 "Reference MD5
        // calculation"
        assert_eq!(
            calculate_normalized_sequence_digest(b"ACGT ACGT ACGT\nacgt acgt acgt\n... 12345 !!!"),
            [
                0xdf, 0xab, 0xdb, 0xb3, 0x6e, 0x23, 0x9a, 0x6d, 0xa8, 0x89, 0x57, 0x84, 0x1f, 0x32,
                0xb8, 0xe4
            ]
        );
    }
}
