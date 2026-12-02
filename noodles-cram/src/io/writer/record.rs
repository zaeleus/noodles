mod convert;
mod feature;

use bstr::BString;
use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::{
        record::{MappingQuality, data::field::Tag},
        record_buf::{QualityScores, Sequence, data::field::Value},
    },
};

pub use self::feature::Feature;
use crate::record::{Flags, MateFlags};

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Record {
    pub(crate) bam_flags: sam::alignment::record::Flags,
    pub(crate) cram_flags: Flags,
    pub(crate) reference_sequence_id: Option<usize>,
    pub(crate) read_length: usize,
    pub(crate) alignment_start: Option<Position>,
    pub(crate) alignment_span_delta: isize,
    pub(crate) read_group_id: Option<usize>,
    pub(crate) name: Option<BString>,
    pub(crate) mate_flags: MateFlags,
    pub(crate) mate_reference_sequence_id: Option<usize>,
    pub(crate) mate_alignment_start: Option<Position>,
    pub(crate) template_length: i32,
    pub(crate) mate_distance: Option<usize>,
    pub(crate) tag_set_id: usize,
    pub(crate) data: Vec<(Tag, Value)>,
    pub(crate) features: Vec<Feature>,
    pub(crate) mapping_quality: Option<MappingQuality>,
    pub(crate) sequence: Sequence,
    pub(crate) quality_scores: QualityScores,
}

impl Record {
    pub fn alignment_span(&self) -> Option<usize> {
        if self.bam_flags.is_unmapped() {
            return None;
        }

        let span = self
            .read_length
            .checked_add_signed(self.alignment_span_delta)
            .expect("invalid alignment span");

        if span == 0 { None } else { Some(span) }
    }

    pub fn alignment_end(&self) -> Option<Position> {
        self.alignment_start
            .and_then(|start| match self.alignment_span() {
                Some(span) => {
                    let end = usize::from(start) + span - 1;
                    Position::new(end)
                }
                None => Some(start),
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_alignment_span() {
        let record = Record {
            bam_flags: sam::alignment::record::Flags::UNMAPPED,
            read_length: 4,
            ..Default::default()
        };
        assert!(record.alignment_span().is_none());

        let record = Record {
            read_length: 0,
            ..Default::default()
        };
        assert!(record.alignment_span().is_none());

        let record = Record {
            read_length: 4,
            ..Default::default()
        };
        assert_eq!(record.alignment_span(), Some(4));

        let record = Record {
            read_length: 20,
            alignment_span_delta: 1,
            ..Default::default()
        };
        assert_eq!(record.alignment_span(), Some(21));

        let record = Record {
            read_length: 20,
            alignment_span_delta: -4,
            ..Default::default()
        };
        assert_eq!(record.alignment_span(), Some(16));
    }
}
