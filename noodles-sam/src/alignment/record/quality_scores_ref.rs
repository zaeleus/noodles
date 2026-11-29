use std::io;

use super::QualityScores;

#[doc(hidden)]
pub enum QualityScoresRef<'a> {
    Raw(&'a [u8]),
    Offset(&'a [u8], u8),
    QualityScores(Box<dyn QualityScores + 'a>),
}

impl QualityScoresRef<'_> {
    pub fn is_empty(&self) -> bool {
        match self {
            Self::Raw(src) => src.is_empty(),
            Self::Offset(src, _) => src.is_empty(),
            Self::QualityScores(quality_scores) => quality_scores.is_empty(),
        }
    }

    pub fn len(&self) -> usize {
        match self {
            Self::Raw(src) => src.len(),
            Self::Offset(src, _) => src.len(),
            Self::QualityScores(quality_scores) => quality_scores.len(),
        }
    }

    pub fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        match self {
            Self::Raw(src) => {
                dst.clear();
                dst.extend_from_slice(src);
                Ok(())
            }
            Self::Offset(src, offset) => {
                dst.clear();

                if src.iter().all(|&b| b >= *offset) {
                    dst.extend(src.iter().map(|&b| b - *offset));
                    Ok(())
                } else {
                    Err(io::Error::new(io::ErrorKind::InvalidData, "invalid score"))
                }
            }
            Self::QualityScores(quality_scores) => quality_scores.try_clone_into_vec(dst),
        }
    }
}
