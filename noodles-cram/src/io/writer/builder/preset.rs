use crate::{
    codecs::{Encoder, rans_4x8},
    container::{
        BlockContentEncoderMap,
        compression_header::data_series_encodings::{
            DataSeries, data_series::STANDARD_DATA_SERIES,
        },
    },
};

/// A CRAM compression preset.
#[derive(Default)]
pub enum Preset {
    /// A fast preset tuned for speed.
    ///
    /// Each slice includes up to 10240 recorsd. Encoders include gzip (compression level 1), rANS
    /// 4x8 (order 0), and rANS 4x8 (order 1).
    Fast,
    /// A balanced medium preset.
    ///
    /// Each slice includes up to 10240 records. Encoders include gzip (compression level 6), rANS
    /// 4x8 (order 0), and rANS 4x8 (order 1).
    #[default]
    Medium,
    /// A slow preset tuned for compression rate.
    ///
    /// Each slice includes up to 25600 records. Encoders include gzip (compression level 6), rANS
    /// 4x8 (order 0), rANS 4x8 (order 1), and bzip2 (compression level 9).
    Slow,
}

impl Preset {
    pub(crate) fn records_per_slice(&self) -> usize {
        match self {
            Self::Fast | Self::Medium => 10240,
            Self::Slow => 25600,
        }
    }

    pub(crate) fn block_content_encoder_map(&self) -> BlockContentEncoderMap {
        match self {
            Self::Fast => build_fast_block_content_encoder_map(),
            Self::Medium => build_medium_block_content_encoder_map(),
            Self::Slow => build_slow_block_content_encoder_map(),
        }
    }
}

fn build_fast_block_content_encoder_map() -> BlockContentEncoderMap {
    let gzip_fast = Some(Encoder::Gzip(flate2::Compression::fast()));
    let rans4x8_0 = Some(Encoder::Rans4x8(rans_4x8::Order::Zero));
    let rans4x8_1 = Some(Encoder::Rans4x8(rans_4x8::Order::One));

    let data_series_encoders = STANDARD_DATA_SERIES.map(|data_series| match data_series {
        DataSeries::BamFlags
        | DataSeries::ReferenceSequenceIds
        | DataSeries::MateReferenceSequenceIds
        | DataSeries::TagSetIds
        | DataSeries::FeatureCodes
        | DataSeries::StretchesOfQualityScores
        | DataSeries::BaseSubstitutionCodes
        | DataSeries::MappingQualities
        | DataSeries::Bases
        | DataSeries::QualityScores => rans4x8_1.clone(),

        DataSeries::CramFlags
        | DataSeries::ReadGroupIds
        | DataSeries::MateFlags
        | DataSeries::FeatureCounts
        | DataSeries::DeletionLengths
        | DataSeries::PaddingLengths
        | DataSeries::HardClipLengths => rans4x8_0.clone(),

        DataSeries::AlignmentStarts | DataSeries::FeaturePositionDeltas => rans4x8_0.clone(),

        DataSeries::MateDistances | DataSeries::ReferenceSkipLengths => gzip_fast.clone(),

        DataSeries::ReadLengths
        | DataSeries::MateAlignmentStarts
        | DataSeries::StretchesOfBases
        | DataSeries::InsertionBases
        | DataSeries::SoftClipBases => gzip_fast.clone(),

        DataSeries::Names | DataSeries::TemplateLengths => gzip_fast.clone(),

        DataSeries::ReservedTc | DataSeries::ReservedTn => unreachable!(),
    });

    BlockContentEncoderMap {
        core_data_encoder: None,
        data_series_encoders,
        tag_values_encoders: Default::default(),
        default_encoder: gzip_fast,
    }
}

fn build_medium_block_content_encoder_map() -> BlockContentEncoderMap {
    let gzip_default = Some(Encoder::Gzip(flate2::Compression::default()));
    let rans4x8_0 = Some(Encoder::Rans4x8(rans_4x8::Order::Zero));
    let rans4x8_1 = Some(Encoder::Rans4x8(rans_4x8::Order::One));

    let data_series_encoders = STANDARD_DATA_SERIES.map(|data_series| match data_series {
        DataSeries::BamFlags
        | DataSeries::ReferenceSequenceIds
        | DataSeries::MateReferenceSequenceIds
        | DataSeries::TagSetIds
        | DataSeries::FeatureCodes
        | DataSeries::StretchesOfQualityScores
        | DataSeries::BaseSubstitutionCodes
        | DataSeries::MappingQualities
        | DataSeries::Bases
        | DataSeries::QualityScores => rans4x8_1.clone(),

        DataSeries::CramFlags
        | DataSeries::ReadGroupIds
        | DataSeries::MateFlags
        | DataSeries::FeatureCounts
        | DataSeries::DeletionLengths
        | DataSeries::PaddingLengths
        | DataSeries::HardClipLengths => rans4x8_0.clone(),

        DataSeries::AlignmentStarts | DataSeries::FeaturePositionDeltas => gzip_default.clone(),

        DataSeries::MateDistances | DataSeries::ReferenceSkipLengths => gzip_default.clone(),

        DataSeries::ReadLengths
        | DataSeries::MateAlignmentStarts
        | DataSeries::StretchesOfBases
        | DataSeries::InsertionBases
        | DataSeries::SoftClipBases => gzip_default.clone(),

        DataSeries::Names | DataSeries::TemplateLengths => gzip_default.clone(),

        DataSeries::ReservedTc | DataSeries::ReservedTn => unreachable!(),
    });

    BlockContentEncoderMap {
        core_data_encoder: None,
        data_series_encoders,
        tag_values_encoders: Default::default(),
        default_encoder: gzip_default,
    }
}

fn build_slow_block_content_encoder_map() -> BlockContentEncoderMap {
    let gzip_default = Some(Encoder::Gzip(flate2::Compression::default()));
    let rans4x8_0 = Some(Encoder::Rans4x8(rans_4x8::Order::Zero));
    let rans4x8_1 = Some(Encoder::Rans4x8(rans_4x8::Order::One));
    let bzip2_best = Some(Encoder::Bzip2(bzip2::Compression::best()));

    let data_series_encoders = STANDARD_DATA_SERIES.map(|data_series| match data_series {
        DataSeries::BamFlags
        | DataSeries::ReferenceSequenceIds
        | DataSeries::MateReferenceSequenceIds
        | DataSeries::TagSetIds
        | DataSeries::FeatureCodes
        | DataSeries::StretchesOfQualityScores
        | DataSeries::BaseSubstitutionCodes
        | DataSeries::MappingQualities
        | DataSeries::Bases
        | DataSeries::QualityScores => rans4x8_1.clone(),

        DataSeries::CramFlags
        | DataSeries::ReadGroupIds
        | DataSeries::MateFlags
        | DataSeries::FeatureCounts
        | DataSeries::DeletionLengths
        | DataSeries::PaddingLengths
        | DataSeries::HardClipLengths => rans4x8_0.clone(),

        DataSeries::AlignmentStarts | DataSeries::FeaturePositionDeltas => gzip_default.clone(),

        DataSeries::MateDistances | DataSeries::ReferenceSkipLengths => gzip_default.clone(),

        DataSeries::ReadLengths
        | DataSeries::MateAlignmentStarts
        | DataSeries::StretchesOfBases
        | DataSeries::InsertionBases
        | DataSeries::SoftClipBases => bzip2_best.clone(),

        DataSeries::Names | DataSeries::TemplateLengths => bzip2_best.clone(),

        DataSeries::ReservedTc | DataSeries::ReservedTn => unreachable!(),
    });

    BlockContentEncoderMap {
        core_data_encoder: None,
        data_series_encoders,
        tag_values_encoders: Default::default(),
        default_encoder: bzip2_best,
    }
}
