use std::{io, mem};

use crate::alignment::record::cigar::{Op, op::Kind};

use super::Cigar;

const FOUR_BYTE_PACKED_CHUNK_SIZE: usize = mem::size_of::<u32>();

#[doc(hidden)]
pub enum CigarRef<'a> {
    FourBytePacked(&'a [u8]),
    Cigar(Box<dyn Cigar + 'a>),
}

impl CigarRef<'_> {
    pub fn is_empty(&self) -> bool {
        match self {
            Self::FourBytePacked(src) => src.is_empty(),
            Self::Cigar(cigar) => cigar.is_empty(),
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Self::FourBytePacked(src) => src.len() / FOUR_BYTE_PACKED_CHUNK_SIZE,
            Self::Cigar(cigar) => cigar.len(),
        }
    }

    pub fn try_clone_into_vec(&self, dst: &mut Vec<Op>) -> io::Result<()> {
        match self {
            Self::FourBytePacked(src) => {
                dst.clear();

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
            Self::Cigar(cigar) => cigar.try_clone_into_vec(dst),
        }
    }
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
