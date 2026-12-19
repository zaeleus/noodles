//! Alignment record CIGAR operations.

pub mod op;

#[doc(hidden)]
pub mod iter;

use std::io;

use self::op::Kind;
pub use self::op::Op;

#[doc(hidden)]
pub enum Encoding<'a> {
    FourBytePacked(&'a [u8]),
}

/// Alignment record CIGAR operations.
pub trait Cigar {
    /// Returns whether there are any operations.
    fn is_empty(&self) -> bool;

    /// Returns the number of operations.
    fn len(&self) -> usize;

    /// Returns an iterator over operations.
    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<Op>> + '_>;

    /// Calculates the alignment span over the reference sequence.
    fn alignment_span(&self) -> io::Result<usize> {
        let mut span = 0;

        for result in self.iter() {
            let op = result?;

            if op.kind().consumes_reference() {
                span += op.len();
            }
        }

        Ok(span)
    }

    /// Calculates the read length.
    fn read_length(&self) -> io::Result<usize> {
        let mut length = 0;

        for result in self.iter() {
            let op = result?;

            if op.kind().consumes_read() {
                length += op.len();
            }
        }

        Ok(length)
    }

    #[doc(hidden)]
    fn encoding(&self) -> Option<Encoding<'_>> {
        None
    }

    #[doc(hidden)]
    fn try_clone_into_vec(&self, dst: &mut Vec<Op>) -> io::Result<()> {
        dst.clear();

        match self.encoding() {
            Some(Encoding::FourBytePacked(src)) => clone_four_byte_packed_into_vec(src, dst),
            None => {
                let iter = self.iter();
                dst.reserve(iter.size_hint().0);

                for result in iter {
                    let op = result?;
                    dst.push(op);
                }

                Ok(())
            }
        }
    }
}

fn clone_four_byte_packed_into_vec(src: &[u8], dst: &mut Vec<Op>) -> io::Result<()> {
    let (chunks, []) = src.as_chunks() else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid CIGAR src",
        ));
    };

    dst.reserve(chunks.len());

    for chunk in chunks {
        let n = u32::from_le_bytes(*chunk);
        let op = decode_op(n)?;
        dst.push(op);
    }

    Ok(())
}

pub(crate) fn decode_op(n: u32) -> io::Result<Op> {
    let kind = match n & 0x0f {
        0 => Kind::Match,
        1 => Kind::Insertion,
        2 => Kind::Deletion,
        3 => Kind::Skip,
        4 => Kind::SoftClip,
        5 => Kind::HardClip,
        6 => Kind::Pad,
        7 => Kind::SequenceMatch,
        8 => Kind::SequenceMismatch,
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid CIGAR op kind",
            ));
        }
    };

    let len = usize::try_from(n >> 4).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    Ok(Op::new(kind, len))
}

impl<'a> IntoIterator for &'a dyn Cigar {
    type Item = io::Result<Op>;
    type IntoIter = Box<dyn Iterator<Item = Self::Item> + 'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl Cigar for Box<dyn Cigar + '_> {
    fn is_empty(&self) -> bool {
        (**self).is_empty()
    }

    fn len(&self) -> usize {
        (**self).len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<Op>> + '_> {
        (**self).iter()
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<Op>) -> io::Result<()> {
        (**self).try_clone_into_vec(dst)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct T(Vec<Op>);

    impl Cigar for T {
        fn is_empty(&self) -> bool {
            self.0.is_empty()
        }

        fn len(&self) -> usize {
            self.0.len()
        }

        fn iter(&self) -> Box<dyn Iterator<Item = io::Result<Op>> + '_> {
            Box::new(self.0.iter().copied().map(Ok))
        }
    }

    #[test]
    fn test_into_iter() -> io::Result<()> {
        let cigar: &dyn Cigar = &T(vec![Op::new(Kind::Match, 4)]);

        assert_eq!(
            cigar.into_iter().collect::<io::Result<Vec<_>>>()?,
            [Op::new(Kind::Match, 4)]
        );

        Ok(())
    }

    #[test]
    fn test_alignment_span() -> io::Result<()> {
        let cigar: &dyn Cigar = &T(vec![
            Op::new(Kind::Match, 36),
            Op::new(Kind::Deletion, 4),
            Op::new(Kind::SoftClip, 8),
        ]);

        assert_eq!(cigar.alignment_span()?, 40);

        Ok(())
    }

    #[test]
    fn test_read_length() -> io::Result<()> {
        let cigar: &dyn Cigar = &T(vec![
            Op::new(Kind::Match, 36),
            Op::new(Kind::Deletion, 4),
            Op::new(Kind::SoftClip, 8),
        ]);

        assert_eq!(cigar.read_length()?, 44);

        Ok(())
    }
}
