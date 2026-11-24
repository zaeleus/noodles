use super::{
    ExternalDataReaders,
    codec::{Byte, ByteArray, Integer},
};
use crate::container::compression_header::{self, data_series_encodings::DataSeries};

pub(super) struct DataSeriesEncodings<'ch> {
    pub(super) bam_flags: Integer<'ch>,
    pub(super) cram_flags: Integer<'ch>,
    pub(super) reference_sequence_ids: Integer<'ch>,
    pub(super) read_lengths: Integer<'ch>,
    pub(super) alignment_starts: Integer<'ch>,
    pub(super) read_group_ids: Integer<'ch>,
    pub(super) names: ByteArray<'ch>,
    pub(super) mate_flags: Integer<'ch>,
    pub(super) mate_reference_sequence_ids: Integer<'ch>,
    pub(super) mate_alignment_starts: Integer<'ch>,
    pub(super) template_lengths: Integer<'ch>,
    pub(super) mate_distances: Integer<'ch>,
    pub(super) tag_set_ids: Integer<'ch>,
    pub(super) feature_counts: Integer<'ch>,
    pub(super) feature_codes: Byte<'ch>,
    pub(super) feature_position_deltas: Integer<'ch>,
    pub(super) deletion_lengths: Integer<'ch>,
    pub(super) stretches_of_bases: ByteArray<'ch>,
    pub(super) stretches_of_quality_scores: ByteArray<'ch>,
    pub(super) base_substitution_codes: Byte<'ch>,
    pub(super) insertion_bases: ByteArray<'ch>,
    pub(super) reference_skip_lengths: Integer<'ch>,
    pub(super) padding_lengths: Integer<'ch>,
    pub(super) hard_clip_lengths: Integer<'ch>,
    pub(super) soft_clip_bases: ByteArray<'ch>,
    pub(super) mapping_qualities: Integer<'ch>,
    pub(super) bases: Byte<'ch>,
    pub(super) quality_scores: Byte<'ch>,
}

impl<'ch> DataSeriesEncodings<'ch> {
    pub(super) fn resolve(
        encodings: &'ch compression_header::DataSeriesEncodings,
        readers: &ExternalDataReaders<'_>,
    ) -> Self {
        Self {
            bam_flags: Integer::resolve(encodings.bam_flags(), DataSeries::BamFlags, readers),
            cram_flags: Integer::resolve(encodings.cram_flags(), DataSeries::CramFlags, readers),
            reference_sequence_ids: Integer::resolve(
                encodings.reference_sequence_ids(),
                DataSeries::ReferenceSequenceIds,
                readers,
            ),
            read_lengths: Integer::resolve(
                encodings.read_lengths(),
                DataSeries::ReadLengths,
                readers,
            ),
            alignment_starts: Integer::resolve(
                encodings.alignment_starts(),
                DataSeries::AlignmentStarts,
                readers,
            ),
            read_group_ids: Integer::resolve(
                encodings.read_group_ids(),
                DataSeries::ReadGroupIds,
                readers,
            ),
            names: ByteArray::resolve(encodings.names(), DataSeries::Names, readers),
            mate_flags: Integer::resolve(encodings.mate_flags(), DataSeries::MateFlags, readers),
            mate_reference_sequence_ids: Integer::resolve(
                encodings.mate_reference_sequence_ids(),
                DataSeries::MateReferenceSequenceIds,
                readers,
            ),
            mate_alignment_starts: Integer::resolve(
                encodings.mate_alignment_starts(),
                DataSeries::MateAlignmentStarts,
                readers,
            ),
            template_lengths: Integer::resolve(
                encodings.template_lengths(),
                DataSeries::TemplateLengths,
                readers,
            ),
            mate_distances: Integer::resolve(
                encodings.mate_distances(),
                DataSeries::MateDistances,
                readers,
            ),
            tag_set_ids: Integer::resolve(encodings.tag_set_ids(), DataSeries::TagSetIds, readers),
            feature_counts: Integer::resolve(
                encodings.feature_counts(),
                DataSeries::FeatureCounts,
                readers,
            ),
            feature_codes: Byte::resolve(
                encodings.feature_codes(),
                DataSeries::FeatureCodes,
                readers,
            ),
            feature_position_deltas: Integer::resolve(
                encodings.feature_position_deltas(),
                DataSeries::FeaturePositionDeltas,
                readers,
            ),
            deletion_lengths: Integer::resolve(
                encodings.deletion_lengths(),
                DataSeries::DeletionLengths,
                readers,
            ),
            stretches_of_bases: ByteArray::resolve(
                encodings.stretches_of_bases(),
                DataSeries::StretchesOfBases,
                readers,
            ),
            stretches_of_quality_scores: ByteArray::resolve(
                encodings.stretches_of_quality_scores(),
                DataSeries::StretchesOfQualityScores,
                readers,
            ),
            base_substitution_codes: Byte::resolve(
                encodings.base_substitution_codes(),
                DataSeries::BaseSubstitutionCodes,
                readers,
            ),
            insertion_bases: ByteArray::resolve(
                encodings.insertion_bases(),
                DataSeries::InsertionBases,
                readers,
            ),
            reference_skip_lengths: Integer::resolve(
                encodings.reference_skip_lengths(),
                DataSeries::ReferenceSkipLengths,
                readers,
            ),
            padding_lengths: Integer::resolve(
                encodings.padding_lengths(),
                DataSeries::PaddingLengths,
                readers,
            ),
            hard_clip_lengths: Integer::resolve(
                encodings.hard_clip_lengths(),
                DataSeries::HardClipLengths,
                readers,
            ),
            soft_clip_bases: ByteArray::resolve(
                encodings.soft_clip_bases(),
                DataSeries::SoftClipBases,
                readers,
            ),
            mapping_qualities: Integer::resolve(
                encodings.mapping_qualities(),
                DataSeries::MappingQualities,
                readers,
            ),
            bases: Byte::resolve(encodings.bases(), DataSeries::Bases, readers),
            quality_scores: Byte::resolve(
                encodings.quality_scores(),
                DataSeries::QualityScores,
                readers,
            ),
        }
    }
}
