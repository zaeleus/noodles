use std::io;

use noodles_bam as bam;
use noodles_sam as sam;

/// Alignment record quality scores.
pub struct QualityScores<'a>(Inner<'a>);

enum Inner<'a> {
    Sam(sam::record::QualityScores<'a>),
    Bam(bam::record::QualityScores<'a>),
    Cram(&'a sam::alignment::record_buf::QualityScores),
}

impl<'a> QualityScores<'a> {
    pub(super) fn sam(quality_scores: sam::record::QualityScores<'a>) -> Self {
        Self(Inner::Sam(quality_scores))
    }

    pub(super) fn bam(quality_scores: bam::record::QualityScores<'a>) -> Self {
        Self(Inner::Bam(quality_scores))
    }

    pub(super) fn cram(quality_scores: &'a sam::alignment::record_buf::QualityScores) -> Self {
        Self(Inner::Cram(quality_scores))
    }
}

impl sam::alignment::record::QualityScores for QualityScores<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Sam(quality_scores) => quality_scores.is_empty(),
            Inner::Bam(quality_scores) => quality_scores.is_empty(),
            Inner::Cram(quality_scores) => quality_scores.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Sam(quality_scores) => quality_scores.len(),
            Inner::Bam(quality_scores) => quality_scores.len(),
            Inner::Cram(quality_scores) => quality_scores.len(),
        }
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        match &self.0 {
            Inner::Sam(quality_scores) => {
                sam::alignment::record::QualityScores::iter(quality_scores)
            }
            Inner::Bam(quality_scores) => {
                sam::alignment::record::QualityScores::iter(quality_scores)
            }
            Inner::Cram(quality_scores) => {
                sam::alignment::record::QualityScores::iter(quality_scores)
            }
        }
    }

    fn encoding(&self) -> Option<sam::alignment::record::quality_scores::Encoding<'_>> {
        match &self.0 {
            Inner::Sam(quality_scores) => {
                sam::alignment::record::QualityScores::encoding(quality_scores)
            }
            Inner::Bam(quality_scores) => {
                sam::alignment::record::QualityScores::encoding(quality_scores)
            }
            Inner::Cram(quality_scores) => {
                sam::alignment::record::QualityScores::encoding(quality_scores)
            }
        }
    }
}
