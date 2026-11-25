mod name;

use std::{borrow::Cow, ops::Range};

use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::record::{MappingQuality, data::field::Tag},
};

pub(crate) use self::name::Name;
use crate::{
    container::compression_header::preservation_map::SubstitutionMatrix,
    io::reader::container::slice::ReferenceSequences,
    record::{Feature, Flags, data::field::Value},
};

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Record<'c> {
    pub(crate) id: u64,
    pub(crate) reference_sequence_index: Option<usize>,
    pub(crate) bam_flags: sam::alignment::record::Flags,
    pub(crate) cram_flags: Flags,
    pub(crate) reference_sequence_id: Option<usize>,
    pub(crate) read_length: usize,
    pub(crate) alignment_start: Option<Position>,
    pub(crate) alignment_span_delta: isize,
    pub(crate) read_group_id: Option<usize>,
    pub(crate) name: Option<Name<'c>>,
    pub(crate) mate_reference_sequence_id: Option<usize>,
    pub(crate) mate_alignment_start: Option<Position>,
    pub(crate) template_length: i32,
    pub(crate) mate_distance: Option<usize>,
    pub(crate) data_range: Range<usize>,
    pub(crate) sequence: Cow<'c, [u8]>,
    pub(crate) features_range: Range<usize>,
    pub(crate) mapping_quality: Option<MappingQuality>,
    pub(crate) quality_scores: Cow<'c, [u8]>,
}

impl<'c> Record<'c> {
    fn alignment_span(&self) -> Option<usize> {
        if self.bam_flags.is_unmapped() {
            return None;
        }

        let span = self
            .read_length
            .checked_add_signed(self.alignment_span_delta)
            .expect("invalid alignment span");

        if span == 0 { None } else { Some(span) }
    }

    pub(crate) fn alignment_end(&self) -> Option<Position> {
        self.alignment_start
            .and_then(|start| match self.alignment_span() {
                Some(span) => {
                    let end = usize::from(start) + span - 1;
                    Position::new(end)
                }
                None => Some(start),
            })
    }

    pub(super) fn as_record<'a>(
        &'a self,
        header: &'a sam::Header,
        reference_sequences: &'a ReferenceSequences<'c>,
        substitution_matrix: &'a SubstitutionMatrix,
        data: &'a [(Tag, Value<'c>)],
        features: &'a [Feature<'c>],
    ) -> crate::Record<'a> {
        let reference_sequence = self
            .reference_sequence_index
            .and_then(|i| reference_sequences.get(i));

        crate::Record {
            header: Some(header),
            reference_sequence,
            substitution_matrix,
            bam_flags: self.bam_flags,
            cram_flags: self.cram_flags,
            reference_sequence_id: self.reference_sequence_id,
            read_length: self.read_length,
            alignment_start: self.alignment_start,
            alignment_span_delta: self.alignment_span_delta,
            read_group_id: self.read_group_id,
            name: self.name.as_ref().map(|name| name.as_ref()),
            mate_reference_sequence_id: self.mate_reference_sequence_id,
            mate_alignment_start: self.mate_alignment_start,
            template_length: self.template_length,
            data: &data[self.data_range.clone()],
            sequence: &self.sequence,
            features: &features[self.features_range.clone()],
            mapping_quality: self.mapping_quality,
            quality_scores: &self.quality_scores,
        }
    }
}

impl Default for Record<'_> {
    fn default() -> Self {
        Self {
            id: 0,
            reference_sequence_index: None,
            bam_flags: sam::alignment::record::Flags::UNMAPPED,
            cram_flags: Flags::default(),
            reference_sequence_id: None,
            read_length: 0,
            alignment_start: None,
            alignment_span_delta: 0,
            read_group_id: None,
            name: None,
            mate_reference_sequence_id: None,
            mate_alignment_start: None,
            template_length: 0,
            mate_distance: None,
            data_range: 0..0,
            sequence: Cow::from(&[]),
            features_range: 0..0,
            mapping_quality: None,
            quality_scores: Cow::from(&[]),
        }
    }
}
