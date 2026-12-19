mod iter;

use noodles_core::Position;
use noodles_sam as sam;

use self::iter::Iter;
use super::Feature;
use crate::container::compression_header::preservation_map::{
    SubstitutionMatrix, substitution_matrix::Base,
};

/// A CRAM record sequence.
pub struct Sequence<'r, 'c: 'r>(Inner<'r, 'c>);

enum Inner<'r, 'c> {
    Bases(&'r [u8]),
    Features {
        reference_sequence: Option<&'c [u8]>,
        substitution_matrix: &'r SubstitutionMatrix,
        features: &'r [Feature<'c>],
        alignment_start: Position,
        read_length: usize,
    },
}

impl<'r, 'c: 'r> Sequence<'r, 'c> {
    pub(super) fn bases(src: &'r [u8]) -> Self {
        Self(Inner::Bases(src))
    }

    pub(super) fn features(
        reference_sequence: Option<&'c [u8]>,
        substitution_matrix: &'r SubstitutionMatrix,
        features: &'r [Feature<'c>],
        alignment_start: Position,
        read_length: usize,
    ) -> Self {
        Self(Inner::Features {
            reference_sequence,
            substitution_matrix,
            features,
            alignment_start,
            read_length,
        })
    }
}

impl sam::alignment::record::Sequence for Sequence<'_, '_> {
    fn is_empty(&self) -> bool {
        match self.0 {
            Inner::Bases(src) => src.is_empty(),
            Inner::Features { read_length, .. } => read_length == 0,
        }
    }

    fn len(&self) -> usize {
        match self.0 {
            Inner::Bases(src) => src.len(),
            Inner::Features { read_length, .. } => read_length,
        }
    }

    fn get(&self, i: usize) -> Option<u8> {
        match self.0 {
            Inner::Bases(src) => src.get(i).copied(),
            Inner::Features { .. } => self.iter().nth(i),
        }
    }

    fn iter(&self) -> impl Iterator<Item = u8> + '_ {
        enum SequenceIter<B, F> {
            Bases(B),
            Features(F),
        }

        impl<B, F> Iterator for SequenceIter<B, F>
        where
            B: Iterator<Item = u8>,
            F: Iterator<Item = u8>,
        {
            type Item = u8;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    SequenceIter::Bases(iter) => iter.next(),
                    SequenceIter::Features(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    SequenceIter::Bases(iter) => iter.size_hint(),
                    SequenceIter::Features(iter) => iter.size_hint(),
                }
            }
        }

        match self.0 {
            Inner::Bases(src) => SequenceIter::Bases(src.iter().copied()),
            Inner::Features {
                reference_sequence,
                substitution_matrix,
                features,
                alignment_start,
                read_length,
            } => SequenceIter::Features(Iter::new(
                reference_sequence,
                substitution_matrix,
                features,
                alignment_start,
                read_length,
            )),
        }
    }

    fn encoding(&self) -> Option<sam::alignment::record::sequence::Encoding<'_>> {
        match self.0 {
            Inner::Bases(src) => Some(sam::alignment::record::sequence::Encoding::Raw(src)),
            Inner::Features { .. } => None,
        }
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        match self.0 {
            Inner::Bases(src) => {
                dst.clear();
                dst.extend(src);
            }
            Inner::Features {
                reference_sequence,
                substitution_matrix,
                features,
                alignment_start,
                read_length,
            } => clone_features_into_vec(
                reference_sequence,
                substitution_matrix,
                features,
                alignment_start,
                read_length,
                dst,
            ),
        }
    }
}

fn clone_features_into_vec(
    reference_sequence: Option<&[u8]>,
    substitution_matrix: &SubstitutionMatrix,
    features: &[Feature<'_>],
    alignment_start: Position,
    read_length: usize,
    dst: &mut Vec<u8>,
) {
    dst.clear();
    dst.reserve(read_length);

    let mut reference_position = usize::from(alignment_start) - 1;
    let mut read_position = 1;

    for feature in features {
        if matches!(
            feature,
            Feature::Scores { .. } | Feature::QualityScore { .. }
        ) {
            continue;
        }

        let feature_position = usize::from(feature.position());
        let match_len = feature_position - read_position;

        if match_len > 0 {
            let reference_sequence = reference_sequence.expect("missing reference sequence");

            let start = reference_position;
            let end = start + match_len;
            dst.extend(&reference_sequence[start..end]);

            reference_position += match_len;
            read_position += match_len;
        }

        match feature {
            Feature::Bases { bases, .. } => {
                dst.extend_from_slice(bases);
                reference_position += bases.len();
                read_position += bases.len();
            }
            Feature::ReadBase { base, .. } => {
                dst.push(*base);
                reference_position += 1;
                read_position += 1;
            }
            Feature::Substitution { code, .. } => {
                let reference_sequence = reference_sequence.expect("missing reference sequence");

                let raw_reference_base = reference_sequence[reference_position];
                let reference_base = Base::try_from(raw_reference_base).unwrap_or(Base::N);

                let read_base = substitution_matrix.get(reference_base, *code);

                let raw_read_base = if raw_reference_base.is_ascii_lowercase() {
                    u8::from(read_base).to_ascii_lowercase()
                } else {
                    u8::from(read_base)
                };

                dst.push(raw_read_base);

                reference_position += 1;
                read_position += 1;
            }
            Feature::Insertion { bases, .. } | Feature::SoftClip { bases, .. } => {
                dst.extend_from_slice(bases);
                read_position += bases.len();
            }
            Feature::Deletion { len, .. } | Feature::ReferenceSkip { len, .. } => {
                reference_position += *len;
            }
            Feature::InsertBase { base, .. } => {
                dst.push(*base);
                read_position += 1;
            }
            Feature::Padding { .. } | Feature::HardClip { .. } => {}
            Feature::Scores { .. } | Feature::QualityScore { .. } => unreachable!(),
        }
    }

    if read_position <= read_length {
        let reference_sequence = reference_sequence.expect("missing reference sequence");

        let start = reference_position;
        let len = read_length - read_position + 1;
        let end = start + len;
        dst.extend(&reference_sequence[start..end]);
    } else if reference_sequence.is_none() && read_position != read_length + 1 {
        panic!("missing reference sequence");
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    #[test]
    fn test_clone_into_vec() {
        let reference_sequence = b"CGTCYCGTAACACTAG";
        let substitution_matrix = SubstitutionMatrix::default();

        let features = [
            Feature::Bases {
                position: const { Position::new(2).unwrap() },
                bases: Cow::from(b"A"),
            },
            Feature::Scores {
                position: const { Position::new(2).unwrap() },
                quality_scores: Cow::from(&[0]),
            },
            Feature::ReadBase {
                position: const { Position::new(3).unwrap() },
                base: b'C',
                quality_score: 0,
            },
            Feature::Substitution {
                position: const { Position::new(4).unwrap() },
                code: 0b00,
            },
            Feature::Substitution {
                position: const { Position::new(5).unwrap() },
                code: 0b11,
            },
            Feature::Insertion {
                position: const { Position::new(6).unwrap() },
                bases: Cow::from(b"G"),
            },
            Feature::Deletion {
                position: const { Position::new(7).unwrap() },
                len: 1,
            },
            Feature::InsertBase {
                position: const { Position::new(7).unwrap() },
                base: b'A',
            },
            Feature::QualityScore {
                position: const { Position::new(7).unwrap() },
                quality_score: 0,
            },
            Feature::ReferenceSkip {
                position: const { Position::new(8).unwrap() },
                len: 1,
            },
            Feature::SoftClip {
                position: const { Position::new(8).unwrap() },
                bases: Cow::from(b"T"),
            },
            Feature::Padding {
                position: const { Position::new(9).unwrap() },
                len: 1,
            },
            Feature::HardClip {
                position: const { Position::new(9).unwrap() },
                len: 1,
            },
        ];

        let mut actual = Vec::new();

        clone_features_into_vec(
            Some(reference_sequence),
            &substitution_matrix,
            &features,
            Position::MIN,
            9,
            &mut actual,
        );

        assert_eq!(actual, b"CACATGATT");
    }
}
