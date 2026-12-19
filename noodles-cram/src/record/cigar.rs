mod iter;

use std::io;

use noodles_sam::{
    self as sam,
    alignment::record::cigar::{Op, op::Kind},
};

use self::iter::Iter;
use super::Feature;

/// CRAM record CIGAR operations.
pub struct Cigar<'r, 'c: 'r> {
    features: &'r [Feature<'c>],
    is_unmapped: bool,
    read_length: usize,
}

impl<'r, 'c: 'r> Cigar<'r, 'c> {
    pub(super) fn new(features: &'r [Feature<'c>], is_unmapped: bool, read_length: usize) -> Self {
        Self {
            features,
            is_unmapped,
            read_length,
        }
    }

    fn clone_into_vec(&self, dst: &mut Vec<Op>) {
        dst.clear();

        if self.is_unmapped {
            return;
        }

        let mut read_position = 1;

        for feature in self.features {
            let (kind, len) = match feature {
                Feature::Insertion { bases, .. } => (Kind::Insertion, bases.len()),
                Feature::Deletion { len, .. } => (Kind::Deletion, *len),
                Feature::InsertBase { .. } => (Kind::Insertion, 1),
                Feature::ReferenceSkip { len, .. } => (Kind::Skip, *len),
                Feature::SoftClip { bases, .. } => (Kind::SoftClip, bases.len()),
                Feature::Padding { len, .. } => (Kind::Pad, *len),
                Feature::HardClip { len, .. } => (Kind::HardClip, *len),
                _ => continue,
            };

            let feature_position = usize::from(feature.position());

            if feature_position > read_position {
                let match_len = feature_position - read_position;
                read_position = feature_position;
                push_op(dst, Kind::Match, match_len);
            }

            if kind.consumes_read() {
                read_position += len;
            }

            push_op(dst, kind, len);
        }

        if read_position <= self.read_length {
            let len = self.read_length - read_position + 1;
            push_op(dst, Kind::Match, len);
        }
    }
}

fn push_op(dst: &mut Vec<Op>, kind: Kind, len: usize) {
    if let Some(last) = dst.last_mut()
        && last.kind() == kind
    {
        *last = Op::new(kind, last.len() + len);
    } else {
        dst.push(Op::new(kind, len));
    }
}

impl sam::alignment::record::Cigar for Cigar<'_, '_> {
    fn is_empty(&self) -> bool {
        self.is_unmapped
    }

    fn len(&self) -> usize {
        if self.is_unmapped {
            0
        } else {
            self.iter().count()
        }
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<sam::alignment::record::cigar::Op>> + '_> {
        use std::iter;

        use sam::alignment::record::cigar::iter::TrySimplify;

        if self.is_unmapped {
            Box::new(iter::empty())
        } else {
            Box::new(TrySimplify::new(
                Iter::new(self.features, self.read_length).map(Ok),
            ))
        }
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<Op>) -> io::Result<()> {
        self.clone_into_vec(dst);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use noodles_core::Position;

    use super::*;

    #[test]
    fn test_clone_into_vec() {
        let mut buf = Vec::new();

        buf.clear();
        let cigar = Cigar::new(&[], true, 4);
        cigar.clone_into_vec(&mut buf);
        assert!(buf.is_empty());

        buf.clear();
        let cigar = Cigar::new(&[], false, 4);
        cigar.clone_into_vec(&mut buf);
        assert_eq!(buf, [Op::new(Kind::Match, 4)]);

        buf.clear();
        let features = [Feature::SoftClip {
            position: const { Position::new(1).unwrap() },
            bases: Cow::from(b"AT"),
        }];
        let cigar = Cigar::new(&features, false, 4);
        cigar.clone_into_vec(&mut buf);
        assert_eq!(buf, [Op::new(Kind::SoftClip, 2), Op::new(Kind::Match, 2)]);

        buf.clear();
        let features = [Feature::SoftClip {
            position: const { Position::new(4).unwrap() },
            bases: Cow::from(b"G"),
        }];
        let cigar = Cigar::new(&features, false, 4);
        cigar.clone_into_vec(&mut buf);
        assert_eq!(buf, [Op::new(Kind::Match, 3), Op::new(Kind::SoftClip, 1)]);

        buf.clear();
        let features = [Feature::HardClip {
            position: const { Position::new(1).unwrap() },
            len: 2,
        }];
        let cigar = Cigar::new(&features, false, 4);
        cigar.clone_into_vec(&mut buf);
        assert_eq!(buf, [Op::new(Kind::HardClip, 2), Op::new(Kind::Match, 4)]);

        buf.clear();
        let features = [
            Feature::SoftClip {
                position: const { Position::new(1).unwrap() },
                bases: Cow::from(b"A"),
            },
            Feature::Substitution {
                position: const { Position::new(3).unwrap() },
                code: 0,
            },
        ];
        let cigar = Cigar::new(&features, false, 4);
        cigar.clone_into_vec(&mut buf);
        assert_eq!(buf, [Op::new(Kind::SoftClip, 1), Op::new(Kind::Match, 3),]);

        buf.clear();
        let features = [Feature::Substitution {
            position: const { Position::new(2).unwrap() },
            code: 0,
        }];
        let cigar = Cigar::new(&features, false, 4);
        cigar.clone_into_vec(&mut buf);
        assert_eq!(buf, [Op::new(Kind::Match, 4),]);
    }
}
