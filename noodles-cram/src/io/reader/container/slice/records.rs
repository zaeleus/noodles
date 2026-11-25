pub(super) mod record;

use std::{borrow::Cow, iter::FusedIterator, ops::Range, slice};

use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::record::{MappingQuality, data::field::Tag},
};

use self::record::Name;
use super::ReferenceSequences;
use crate::{
    container::compression_header::preservation_map::SubstitutionMatrix,
    record::{Feature, Flags, data::field::Value},
};

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Record<'c> {
    pub(crate) id: u64,
    pub(crate) header: Option<&'c sam::Header>,
    pub(crate) reference_sequence_index: Option<usize>,
    pub(crate) substitution_matrix: &'c SubstitutionMatrix,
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
    fn alignment_span(&self) -> usize {
        self.read_length
            .checked_add_signed(self.alignment_span_delta)
            .expect("invalid alignment span")
    }

    pub(super) fn alignment_end(&self) -> Option<Position> {
        self.alignment_start.and_then(|alignment_start| {
            let end = usize::from(alignment_start) + self.alignment_span() - 1;
            Position::new(end)
        })
    }

    fn as_record<'a>(
        &'a self,
        reference_sequences: &'a ReferenceSequences<'c>,
        data: &'a [(Tag, Value<'c>)],
        features: &'a [Feature<'c>],
    ) -> crate::Record<'a> {
        let reference_sequence = self
            .reference_sequence_index
            .and_then(|i| reference_sequences.get(i));

        crate::Record {
            header: self.header,
            reference_sequence,
            substitution_matrix: self.substitution_matrix,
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
            header: None,
            reference_sequence_index: None,
            substitution_matrix: &SubstitutionMatrix::DEFAULT,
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

/// Records in a slice.
#[derive(Debug)]
pub struct Records<'c> {
    pub(super) records: Vec<Record<'c>>,
    pub(super) reference_sequences: ReferenceSequences<'c>,
    pub(super) data: Vec<(Tag, Value<'c>)>,
    pub(super) features: Vec<Feature<'c>>,
}

impl<'c> Records<'c> {
    /// Returns the number of records in the slice.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Returns whether the slice has records.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Returns an iterator over records in the slice.
    pub fn iter(&self) -> Iter<'_, 'c> {
        Iter {
            records: self.records.iter(),
            reference_sequences: &self.reference_sequences,
            data: &self.data,
            features: &self.features,
        }
    }
}

impl<'a, 'c> IntoIterator for &'a Records<'c> {
    type Item = crate::Record<'a>;
    type IntoIter = Iter<'a, 'c>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub struct Iter<'a, 'c> {
    records: slice::Iter<'a, Record<'c>>,
    reference_sequences: &'a ReferenceSequences<'c>,
    data: &'a [(Tag, Value<'c>)],
    features: &'a [Feature<'c>],
}

impl<'a, 'c> Iterator for Iter<'a, 'c> {
    type Item = crate::Record<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        self.records
            .next()
            .map(|r| r.as_record(self.reference_sequences, self.data, self.features))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.records.size_hint()
    }
}

impl ExactSizeIterator for Iter<'_, '_> {}

impl FusedIterator for Iter<'_, '_> {}
