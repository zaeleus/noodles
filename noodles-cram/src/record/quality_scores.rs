mod iter;

use std::io;

use noodles_sam as sam;

use self::iter::Iter;
use super::Feature;

const MISSING: u8 = 0;

/// CRAM record quality scores.
pub struct QualityScores<'r, 'c: 'r>(Inner<'r, 'c>);

enum Inner<'r, 'c> {
    Scores(&'r [u8]),
    Features {
        features: &'r [Feature<'c>],
        read_length: usize,
    },
}

impl<'r, 'c: 'r> QualityScores<'r, 'c> {
    pub(crate) fn scores(src: &'r [u8]) -> Self {
        Self(Inner::Scores(src))
    }

    pub(crate) fn features(features: &'r [Feature<'c>], read_length: usize) -> Self {
        Self(Inner::Features {
            features,
            read_length,
        })
    }
}

impl sam::alignment::record::QualityScores for QualityScores<'_, '_> {
    fn is_empty(&self) -> bool {
        match self.0 {
            Inner::Scores(src) => src.is_empty(),
            Inner::Features { read_length, .. } => read_length == 0,
        }
    }

    fn len(&self) -> usize {
        match self.0 {
            Inner::Scores(src) => src.len(),
            Inner::Features { read_length, .. } => read_length,
        }
    }

    fn iter(&self) -> impl Iterator<Item = io::Result<u8>> + '_ {
        enum QualityScoresIter<S, F> {
            Scores(S),
            Features(F),
        }

        impl<S, F> Iterator for QualityScoresIter<S, F>
        where
            S: Iterator<Item = io::Result<u8>>,
            F: Iterator<Item = io::Result<u8>>,
        {
            type Item = io::Result<u8>;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    Self::Scores(iter) => iter.next(),
                    Self::Features(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    Self::Scores(iter) => iter.size_hint(),
                    Self::Features(iter) => iter.size_hint(),
                }
            }
        }

        match self.0 {
            Inner::Scores(src) => QualityScoresIter::Scores(src.iter().copied().map(Ok)),
            Inner::Features {
                features,
                read_length,
            } => QualityScoresIter::Features(Iter::new(features, read_length)),
        }
    }

    fn encoding(&self) -> Option<sam::alignment::record::quality_scores::Encoding<'_>> {
        match self.0 {
            Inner::Scores(src) => Some(sam::alignment::record::quality_scores::Encoding::Raw(src)),
            Inner::Features { .. } => None,
        }
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        match self.0 {
            Inner::Scores(src) => {
                dst.clear();
                dst.extend(src);
            }
            Inner::Features {
                features,
                read_length,
            } => clone_features_to_vec(features, read_length, dst),
        }

        Ok(())
    }
}

fn clone_features_to_vec(features: &[Feature<'_>], read_length: usize, dst: &mut Vec<u8>) {
    dst.clear();
    dst.resize(read_length, MISSING);

    for feature in features {
        match feature {
            Feature::Scores {
                position,
                quality_scores,
            } => {
                let start = usize::from(*position) - 1;
                let end = start + quality_scores.len();
                dst[start..end].copy_from_slice(quality_scores);
            }
            Feature::ReadBase {
                position,
                quality_score,
                ..
            }
            | Feature::QualityScore {
                position,
                quality_score,
            } => {
                let i = usize::from(*position) - 1;
                dst[i] = *quality_score;
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use noodles_core::Position;

    use super::*;

    #[test]
    fn test_clone_features_into_vec() {
        let mut buf = Vec::new();

        let features = [
            Feature::ReadBase {
                position: const { Position::new(2).unwrap() },
                base: b'A',
                quality_score: 5,
            },
            Feature::QualityScore {
                position: const { Position::new(3).unwrap() },
                quality_score: 8,
            },
            Feature::Scores {
                position: const { Position::new(5).unwrap() },
                quality_scores: Cow::from(&[13, 21]),
            },
        ];

        buf.clear();
        clone_features_to_vec(&features, 8, &mut buf);
        assert_eq!(buf, [MISSING, 5, 8, MISSING, 13, 21, MISSING, MISSING]);

        buf.clear();
        clone_features_to_vec(&[], 1, &mut buf);
        assert_eq!(buf, [MISSING]);
    }
}
