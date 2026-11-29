mod iter;

use std::io;

use noodles_sam as sam;

use self::iter::Iter;
use super::Feature;

const MISSING: u8 = 0;

pub struct QualityScores<'r, 'c: 'r> {
    features: &'r [Feature<'c>],
    read_length: usize,
}

impl<'r, 'c: 'r> QualityScores<'r, 'c> {
    pub fn new(features: &'r [Feature<'c>], read_length: usize) -> Self {
        Self {
            features,
            read_length,
        }
    }

    fn clone_to_vec(&self, dst: &mut Vec<u8>) {
        dst.clear();
        dst.resize(self.read_length, MISSING);

        for feature in self.features {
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
}

impl sam::alignment::record::QualityScores for QualityScores<'_, '_> {
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn len(&self) -> usize {
        self.read_length
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        Box::new(Iter::new(self.features, self.read_length))
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        self.clone_to_vec(dst);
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

        let quality_scores = QualityScores::new(&features, 8);
        quality_scores.clone_to_vec(&mut buf);
        assert_eq!(buf, [MISSING, 5, 8, MISSING, 13, 21, MISSING, MISSING]);

        buf.clear();
        let quality_scores = QualityScores::new(&[], 1);
        quality_scores.clone_to_vec(&mut buf);
        assert_eq!(buf, [MISSING]);
    }
}
