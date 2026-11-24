mod codec;
mod data;
mod data_series_encodings;
mod external_data_readers;

pub use external_data_readers::ExternalDataReaders;

use std::{borrow::Cow, error, fmt, io, ops::Range};

use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::record::{MappingQuality, data::field::Tag},
};

use self::data_series_encodings::DataSeriesEncodings;
use super::{record::Name, records::Record};
use crate::{
    container::{
        CompressionHeader, ReferenceSequenceContext, block,
        compression_header::{
            data_series_encodings::DataSeries,
            preservation_map::{SubstitutionMatrix, tag_sets},
        },
    },
    io::BitReader,
    record::{Feature, Flags, MateFlags, data::field::Value, feature},
};

#[allow(clippy::enum_variant_names)]
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ReadRecordError {
    MissingDataSeriesEncoding(DataSeries),
    MissingTagEncoding(tag_sets::Key),
}

impl error::Error for ReadRecordError {}

impl fmt::Display for ReadRecordError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDataSeriesEncoding(data_series) => {
                write!(f, "missing data series encoding: {data_series:?}")
            }
            Self::MissingTagEncoding(key) => write!(f, "missing tag encoding: {key:?}"),
        }
    }
}

pub struct Reader<'c, 'ch: 'c> {
    core_data_reader: BitReader<'c>,
    external_data_readers: ExternalDataReaders<'c>,
    reference_sequence_context: ReferenceSequenceContext,
    id: u64,
    prev_alignment_start: Option<Position>,
    records_have_names: bool,
    alignment_starts_are_deltas: bool,
    data_series_encodings: DataSeriesEncodings<'ch>,
    resolved_tag_sets: Vec<Vec<data::Field<'ch>>>,
}

impl<'c, 'ch: 'c> Reader<'c, 'ch> {
    pub fn new(
        compression_header: &'ch CompressionHeader,
        core_data_reader: BitReader<'c>,
        external_data_readers: ExternalDataReaders<'c>,
        reference_sequence_context: ReferenceSequenceContext,
        initial_id: u64,
    ) -> io::Result<Self> {
        let initial_alignment_start = match reference_sequence_context {
            ReferenceSequenceContext::Some(context) => Some(context.alignment_start()),
            _ => None,
        };

        let preservation_map = compression_header.preservation_map();

        let data_series_encodings = DataSeriesEncodings::resolve(
            compression_header.data_series_encodings(),
            &external_data_readers,
        );

        let resolved_tag_sets = resolve_tag_sets(compression_header, &external_data_readers)?;

        Ok(Self {
            core_data_reader,
            external_data_readers,
            reference_sequence_context,
            id: initial_id,
            prev_alignment_start: initial_alignment_start,
            records_have_names: preservation_map.records_have_names(),
            alignment_starts_are_deltas: preservation_map.alignment_starts_are_deltas(),
            data_series_encodings,
            resolved_tag_sets,
        })
    }

    pub(super) fn read_record(
        &mut self,
        data: &mut Vec<(Tag, Value<'c>)>,
        features: &mut Vec<Feature<'c>>,
    ) -> io::Result<Record<'c>> {
        let id = self.id;

        let mut bam_flags = self.read_bam_flags()?;
        let cram_flags = self.read_cram_flags()?;

        let (reference_sequence_id, read_length, alignment_start, read_group_id) =
            self.read_positions()?;

        let mut name = self.read_names()?;

        let (
            mate_flags,
            mate_reference_sequence_id,
            mate_alignment_start,
            template_length,
            mate_distance,
        ) = self.read_mate(&mut bam_flags, cram_flags, &mut name)?;

        let data_range = self.read_data(data)?;

        let (sequence, features_range, alignment_span_delta, mapping_quality, quality_scores) =
            if bam_flags.is_unmapped() {
                let (sequence, quality_scores) =
                    self.read_unmapped_read(cram_flags, read_length)?;
                (sequence, 0..0, 0, None, quality_scores)
            } else {
                let (features_range, alignment_span_delta, mapping_quality, quality_scores) =
                    self.read_mapped_read(cram_flags, read_length, features)?;

                (
                    Cow::from(&[]),
                    features_range,
                    alignment_span_delta,
                    mapping_quality,
                    quality_scores,
                )
            };

        self.id += 1;
        self.prev_alignment_start = alignment_start;

        Ok(Record {
            id,
            header: None,
            reference_sequence: None,
            substitution_matrix: &SubstitutionMatrix::DEFAULT,
            bam_flags,
            cram_flags,
            reference_sequence_id,
            read_length,
            alignment_start,
            alignment_span_delta,
            read_group_id,
            name,
            mate_flags,
            mate_reference_sequence_id,
            mate_alignment_start,
            template_length,
            mate_distance,
            data_range,
            sequence,
            features_range,
            mapping_quality,
            quality_scores,
        })
    }

    fn read_bam_flags(&mut self) -> io::Result<sam::alignment::record::Flags> {
        self.data_series_encodings
            .bam_flags
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                u16::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
            .map(sam::alignment::record::Flags::from)
    }

    fn read_cram_flags(&mut self) -> io::Result<Flags> {
        self.data_series_encodings
            .cram_flags
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                u8::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
            .map(Flags::from)
    }

    #[expect(clippy::type_complexity)]
    fn read_positions(
        &mut self,
    ) -> io::Result<(Option<usize>, usize, Option<Position>, Option<usize>)> {
        let reference_sequence_id = match self.reference_sequence_context {
            ReferenceSequenceContext::Some(context) => Some(context.reference_sequence_id()),
            ReferenceSequenceContext::None => None,
            ReferenceSequenceContext::Many => self.read_reference_sequence_id()?,
        };

        let read_length = self.read_read_length()?;
        let alignment_start = self.read_alignment_start()?;
        let read_group_id = self.read_read_group_id()?;

        Ok((
            reference_sequence_id,
            read_length,
            alignment_start,
            read_group_id,
        ))
    }

    fn read_reference_sequence_id(&mut self) -> io::Result<Option<usize>> {
        const UNMAPPED: i32 = -1;

        self.data_series_encodings
            .reference_sequence_ids
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| match n {
                UNMAPPED => Ok(None),
                _ => usize::try_from(n)
                    .map(Some)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)),
            })
    }

    fn read_read_length(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .read_lengths
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_alignment_start(&mut self) -> io::Result<Option<Position>> {
        let alignment_start_or_delta = self
            .data_series_encodings
            .alignment_starts
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)?;

        let alignment_start = if self.alignment_starts_are_deltas {
            let prev_alignment_start = i32::try_from(
                self.prev_alignment_start
                    .map(usize::from)
                    .unwrap_or_default(),
            )
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

            prev_alignment_start + alignment_start_or_delta
        } else {
            alignment_start_or_delta
        };

        usize::try_from(alignment_start)
            .map(Position::new)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }

    fn read_read_group_id(&mut self) -> io::Result<Option<usize>> {
        // § 10.2 "CRAM positional data" (2021-10-15): "-1 for no group".
        const MISSING: i32 = -1;

        self.data_series_encodings
            .read_group_ids
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| match n {
                MISSING => Ok(None),
                _ => usize::try_from(n)
                    .map(Some)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)),
            })
    }

    fn read_names(&mut self) -> io::Result<Option<Name<'c>>> {
        if self.records_have_names {
            self.read_name()
        } else {
            Ok(None)
        }
    }

    fn read_name(&mut self) -> io::Result<Option<Name<'c>>> {
        const MISSING: &[u8] = b"*";

        self.data_series_encodings
            .names
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .map(|buf| match &buf[..] {
                MISSING => None,
                _ => Some(Name::from(buf)),
            })
    }

    #[expect(clippy::type_complexity)]
    fn read_mate(
        &mut self,
        bam_flags: &mut sam::alignment::record::Flags,
        cram_flags: Flags,
        name: &mut Option<Name<'c>>,
    ) -> io::Result<(
        MateFlags,
        Option<usize>,
        Option<Position>,
        i32,
        Option<usize>,
    )> {
        if cram_flags.is_detached() {
            let mate_flags = self.read_mate_flags()?;

            if mate_flags.is_on_negative_strand() {
                *bam_flags |= sam::alignment::record::Flags::MATE_REVERSE_COMPLEMENTED;
            }

            if mate_flags.is_unmapped() {
                *bam_flags |= sam::alignment::record::Flags::MATE_UNMAPPED;
            }

            if !self.records_have_names {
                *name = self.read_name()?;
            }

            let mate_reference_sequence_id = self.read_mate_reference_sequence_id()?;
            let mate_alignment_start = self.read_mate_alignment_start()?;
            let template_length = self.read_template_length()?;

            Ok((
                mate_flags,
                mate_reference_sequence_id,
                mate_alignment_start,
                template_length,
                None,
            ))
        } else if cram_flags.mate_is_downstream() {
            let mate_distance = self.read_mate_distance()?;
            Ok((MateFlags::default(), None, None, 0, Some(mate_distance)))
        } else {
            Ok((MateFlags::default(), None, None, 0, None))
        }
    }

    fn read_mate_flags(&mut self) -> io::Result<MateFlags> {
        self.data_series_encodings
            .mate_flags
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                u8::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
            .map(MateFlags::from)
    }

    fn read_mate_reference_sequence_id(&mut self) -> io::Result<Option<usize>> {
        const UNMAPPED: i32 = -1;

        self.data_series_encodings
            .mate_reference_sequence_ids
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|id| match id {
                UNMAPPED => Ok(None),
                _ => usize::try_from(id)
                    .map(Some)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)),
            })
    }

    fn read_mate_alignment_start(&mut self) -> io::Result<Option<Position>> {
        self.data_series_encodings
            .mate_alignment_starts
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
            .map(Position::new)
    }

    fn read_template_length(&mut self) -> io::Result<i32> {
        self.data_series_encodings
            .template_lengths
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_mate_distance(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .mate_distances
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_data(&mut self, data: &mut Vec<(Tag, Value<'c>)>) -> io::Result<Range<usize>> {
        let tag_set_id = self.read_tag_set_id()?;

        let tag_set = self
            .resolved_tag_sets
            .get(tag_set_id)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing tag set"))?;

        let start = data.len();
        data.reserve(tag_set.len());

        for field in tag_set {
            let value =
                field.decode(&mut self.core_data_reader, &mut self.external_data_readers)?;

            data.push((field.tag(), value));
        }

        Ok(start..data.len())
    }

    fn read_tag_set_id(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .tag_set_ids
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    #[expect(clippy::type_complexity)]
    fn read_mapped_read(
        &mut self,
        cram_flags: Flags,
        read_length: usize,
        features: &mut Vec<Feature<'c>>,
    ) -> io::Result<(Range<usize>, isize, Option<MappingQuality>, Cow<'c, [u8]>)> {
        let feature_count = self.read_feature_count()?;

        let features_start = features.len();
        features.reserve(feature_count);

        let mut prev_position = 0;
        let mut alignment_span_delta: isize = 0;

        for _ in 0..feature_count {
            let feature = self.read_feature(prev_position)?;
            prev_position = usize::from(feature.position());

            alignment_span_delta = alignment_span_delta
                .checked_add(feature.alignment_span_delta())
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid alignment span")
                })?;

            features.push(feature);
        }

        let mapping_quality = self.read_mapping_quality()?;

        let quality_scores = if cram_flags.quality_scores_are_stored_as_array() {
            self.read_quality_scores(read_length)?
        } else {
            Cow::from(&[])
        };

        Ok((
            features_start..features.len(),
            alignment_span_delta,
            mapping_quality,
            quality_scores,
        ))
    }

    fn read_feature_count(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .feature_counts
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_feature(&mut self, prev_position: usize) -> io::Result<Feature<'c>> {
        use feature::Code;

        let code = self.read_feature_code()?;

        let delta = self.read_feature_position_delta()?;
        let position = Position::try_from(prev_position + delta)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        match code {
            Code::Bases => {
                let bases = self.read_stretches_of_bases()?;
                Ok(Feature::Bases { position, bases })
            }
            Code::Scores => {
                let quality_scores = self.read_stretches_of_quality_scores()?;

                Ok(Feature::Scores {
                    position,
                    quality_scores,
                })
            }
            Code::ReadBase => {
                let base = self.read_base()?;
                let quality_score = self.read_quality_score()?;

                Ok(Feature::ReadBase {
                    position,
                    base,
                    quality_score,
                })
            }
            Code::Substitution => {
                let code = self.read_base_substitution_code()?;
                Ok(Feature::Substitution { position, code })
            }
            Code::Insertion => {
                let bases = self.read_insertion_bases()?;
                Ok(Feature::Insertion { position, bases })
            }
            Code::Deletion => {
                let len = self.read_deletion_length()?;
                Ok(Feature::Deletion { position, len })
            }
            Code::InsertBase => {
                let base = self.read_base()?;
                Ok(Feature::InsertBase { position, base })
            }
            Code::QualityScore => {
                let quality_score = self.read_quality_score()?;

                Ok(Feature::QualityScore {
                    position,
                    quality_score,
                })
            }
            Code::ReferenceSkip => {
                let len = self.read_reference_skip_length()?;
                Ok(Feature::ReferenceSkip { position, len })
            }
            Code::SoftClip => {
                let bases = self.read_soft_clip_bases()?;
                Ok(Feature::SoftClip { position, bases })
            }
            Code::Padding => {
                let len = self.read_padding_length()?;
                Ok(Feature::Padding { position, len })
            }
            Code::HardClip => {
                let len = self.read_hard_clip_length()?;
                Ok(Feature::HardClip { position, len })
            }
        }
    }

    fn read_feature_code(&mut self) -> io::Result<feature::Code> {
        self.data_series_encodings
            .feature_codes
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|id| {
                feature::Code::try_from(id)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_feature_position_delta(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .feature_position_deltas
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_stretches_of_bases(&mut self) -> io::Result<Cow<'c, [u8]>> {
        self.data_series_encodings
            .stretches_of_bases
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_stretches_of_quality_scores(&mut self) -> io::Result<Cow<'c, [u8]>> {
        self.data_series_encodings
            .stretches_of_quality_scores
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_base(&mut self) -> io::Result<u8> {
        self.data_series_encodings
            .bases
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_quality_score(&mut self) -> io::Result<u8> {
        self.data_series_encodings
            .quality_scores
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_base_substitution_code(&mut self) -> io::Result<u8> {
        self.data_series_encodings
            .base_substitution_codes
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_insertion_bases(&mut self) -> io::Result<Cow<'c, [u8]>> {
        self.data_series_encodings
            .insertion_bases
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_deletion_length(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .deletion_lengths
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_reference_skip_length(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .reference_skip_lengths
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_soft_clip_bases(&mut self) -> io::Result<Cow<'c, [u8]>> {
        self.data_series_encodings
            .soft_clip_bases
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
    }

    fn read_padding_length(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .padding_lengths
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_hard_clip_length(&mut self) -> io::Result<usize> {
        self.data_series_encodings
            .hard_clip_lengths
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
    }

    fn read_mapping_quality(
        &mut self,
    ) -> io::Result<Option<sam::alignment::record::MappingQuality>> {
        self.data_series_encodings
            .mapping_qualities
            .decode(&mut self.core_data_reader, &mut self.external_data_readers)
            .and_then(|n| {
                u8::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
            })
            .map(sam::alignment::record::MappingQuality::new)
    }

    #[expect(clippy::type_complexity)]
    fn read_unmapped_read(
        &mut self,
        cram_flags: Flags,
        read_length: usize,
    ) -> io::Result<(Cow<'c, [u8]>, Cow<'c, [u8]>)> {
        let sequence = self.read_sequence(read_length)?;

        let quality_scores = if cram_flags.quality_scores_are_stored_as_array() {
            self.read_quality_scores(read_length)?
        } else {
            Cow::from(&[])
        };

        Ok((sequence, quality_scores))
    }

    fn read_sequence(&mut self, read_length: usize) -> io::Result<Cow<'c, [u8]>> {
        self.data_series_encodings.bases.decode_take(
            &mut self.core_data_reader,
            &mut self.external_data_readers,
            read_length,
        )
    }

    fn read_quality_scores(&mut self, read_length: usize) -> io::Result<Cow<'c, [u8]>> {
        const MISSING: u8 = 0xff;

        let src = self.data_series_encodings.quality_scores.decode_take(
            &mut self.core_data_reader,
            &mut self.external_data_readers,
            read_length,
        )?;

        if src.iter().all(|&n| n == MISSING) {
            Ok(Cow::from(&[]))
        } else {
            Ok(src)
        }
    }
}

fn resolve_tag_sets<'ch>(
    compression_header: &'ch CompressionHeader,
    external_data_readers: &ExternalDataReaders<'_>,
) -> io::Result<Vec<Vec<data::Field<'ch>>>> {
    compression_header
        .preservation_map()
        .tag_sets()
        .iter()
        .map(|tag_set| {
            tag_set
                .iter()
                .map(|&key| {
                    let id = block::ContentId::from(key);

                    let encoding =
                        compression_header.tag_encodings().get(&id).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                ReadRecordError::MissingTagEncoding(key),
                            )
                        })?;

                    Ok(data::Field::resolve(key, encoding, external_data_readers))
                })
                .collect()
        })
        .collect()
}
