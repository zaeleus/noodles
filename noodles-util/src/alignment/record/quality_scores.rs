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

    fn iter(&self) -> impl Iterator<Item = io::Result<u8>> + '_ {
        enum Iter<S, B, C> {
            Sam(S),
            Bam(B),
            Cram(C),
        }

        impl<S, B, C> Iterator for Iter<S, B, C>
        where
            S: Iterator<Item = io::Result<u8>>,
            B: Iterator<Item = io::Result<u8>>,
            C: Iterator<Item = io::Result<u8>>,
        {
            type Item = io::Result<u8>;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    Iter::Sam(iter) => iter.next(),
                    Iter::Bam(iter) => iter.next(),
                    Iter::Cram(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    Iter::Sam(iter) => iter.size_hint(),
                    Iter::Bam(iter) => iter.size_hint(),
                    Iter::Cram(iter) => iter.size_hint(),
                }
            }
        }

        match &self.0 {
            Inner::Sam(quality_scores) => {
                Iter::Sam(sam::alignment::record::QualityScores::iter(quality_scores))
            }
            Inner::Bam(quality_scores) => {
                Iter::Bam(sam::alignment::record::QualityScores::iter(quality_scores))
            }
            Inner::Cram(quality_scores) => {
                Iter::Cram(sam::alignment::record::QualityScores::iter(quality_scores))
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
