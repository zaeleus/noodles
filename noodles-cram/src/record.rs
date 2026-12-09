//! CRAM record.

mod cigar;
pub(crate) mod data;
pub(crate) mod feature;
mod flags;
mod mate_flags;
mod quality_scores;
mod sequence;

use std::{io, iter, marker::PhantomData};

use bstr::{BStr, ByteSlice};
use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::record::{MappingQuality, data::field::Tag},
};

use self::{
    cigar::Cigar,
    data::{Data, field::Value},
    quality_scores::QualityScores,
    sequence::Sequence,
};
pub(crate) use self::{feature::Feature, flags::Flags, mate_flags::MateFlags};
use crate::container::compression_header::preservation_map::SubstitutionMatrix;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct ReferenceSequence<'c> {
    pub(crate) start: Position,
    pub(crate) sequence: &'c [u8],
}

/// A CRAM record.
#[derive(Clone, Debug, PartialEq)]
pub struct Record<'c> {
    pub(crate) header: Option<&'c sam::Header>,
    pub(crate) reference_sequence: Option<ReferenceSequence<'c>>,
    pub(crate) substitution_matrix: &'c SubstitutionMatrix,
    pub(crate) bam_flags: sam::alignment::record::Flags,
    pub(crate) cram_flags: Flags,
    pub(crate) reference_sequence_id: Option<usize>,
    pub(crate) read_length: usize,
    pub(crate) alignment_start: Option<Position>,
    pub(crate) alignment_span_delta: isize,
    pub(crate) read_group_id: Option<usize>,
    pub(crate) name: Option<&'c [u8]>,
    pub(crate) mate_reference_sequence_id: Option<usize>,
    pub(crate) mate_alignment_start: Option<Position>,
    pub(crate) template_length: i32,
    pub(crate) data: &'c [(Tag, Value<'c>)],
    pub(crate) sequence: &'c [u8],
    pub(crate) features: &'c [Feature<'c>],
    pub(crate) mapping_quality: Option<MappingQuality>,
    pub(crate) quality_scores: &'c [u8],
}

impl Record<'_> {
    pub(crate) fn alignment_span(&self) -> Option<usize> {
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
}

impl Record<'_> {
    fn resolved_sequence(&self) -> Sequence<'_, '_> {
        let (reference_sequence, alignment_start) = match self.reference_sequence.as_ref() {
            Some(ReferenceSequence { start, sequence }) => {
                let alignment_start = usize::from(self.alignment_start.unwrap());
                let offset = usize::from(*start);
                let offset_alignment_start = Position::new(alignment_start - offset + 1).unwrap();
                (Some(*sequence), offset_alignment_start)
            }
            None => (None, Position::MIN),
        };

        Sequence::new(
            reference_sequence,
            self.substitution_matrix,
            self.features,
            alignment_start,
            self.read_length,
        )
    }

    /// Converts this record to a [`sam::alignment::RecordBuf`].
    ///
    /// This is [`sam::alignment::RecordBuf::try_from_alignment_record`] with the CIGAR, sequence
    /// and data filled by their concrete types instead of through boxed trait objects.
    pub(crate) fn try_into_record_buf(
        &self,
        header: &sam::Header,
    ) -> io::Result<sam::alignment::RecordBuf> {
        use sam::alignment::Record as _;

        let mut dst = sam::alignment::RecordBuf::default();

        if let Some(name) = self.name() {
            *dst.name_mut() = Some(name.into());
        }

        *dst.flags_mut() = self.flags()?;
        *dst.reference_sequence_id_mut() = self.reference_sequence_id(header).transpose()?;
        *dst.alignment_start_mut() = sam::alignment::Record::alignment_start(self).transpose()?;
        *dst.mapping_quality_mut() = self.mapping_quality().transpose()?;

        Cigar::new(
            self.features,
            self.bam_flags.is_unmapped(),
            self.read_length,
        )
        .clone_into_vec(dst.cigar_mut().as_mut());

        *dst.mate_reference_sequence_id_mut() =
            self.mate_reference_sequence_id(header).transpose()?;
        *dst.mate_alignment_start_mut() = self.mate_alignment_start().transpose()?;
        *dst.template_length_mut() = self.template_length()?;

        let sequence = dst.sequence_mut().as_mut();

        if self.bam_flags.is_unmapped() || self.cram_flags.sequence_is_missing() {
            sequence.clear();
            sequence.extend_from_slice(self.sequence);
        } else {
            self.resolved_sequence().clone_into_vec(sequence);
        }

        self.quality_scores_ref()
            .try_clone_into_vec(dst.quality_scores_mut().as_mut())?;

        let data = dst.data_mut().as_mut_vec();

        if let Some(header) = self.header {
            Data::new(header, self.data, self.read_group_id).try_clone_into_vec(data)?;
        } else {
            data.clear();
        }

        Ok(dst)
    }
}

impl Default for Record<'_> {
    fn default() -> Self {
        Self {
            header: None,
            reference_sequence: None,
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
            data: &[],
            sequence: &[],
            features: &[],
            mapping_quality: None,
            quality_scores: &[],
        }
    }
}

impl sam::alignment::Record for Record<'_> {
    fn name(&self) -> Option<&BStr> {
        self.name.map(|buf| buf.as_bstr())
    }

    fn flags(&self) -> io::Result<sam::alignment::record::Flags> {
        Ok(self.bam_flags)
    }

    fn reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        _: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.reference_sequence_id.map(Ok)
    }

    fn alignment_start(&self) -> Option<io::Result<Position>> {
        self.alignment_start.map(Ok)
    }

    fn mapping_quality(&self) -> Option<io::Result<MappingQuality>> {
        self.mapping_quality.map(Ok)
    }

    fn cigar(&self) -> Box<dyn sam::alignment::record::Cigar + '_> {
        Box::new(Cigar::new(
            self.features,
            self.bam_flags.is_unmapped(),
            self.read_length,
        ))
    }

    fn mate_reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        _: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.mate_reference_sequence_id.map(Ok)
    }

    fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        self.mate_alignment_start.map(Ok)
    }

    fn template_length(&self) -> io::Result<i32> {
        Ok(self.template_length)
    }

    fn sequence(&self) -> Box<dyn sam::alignment::record::Sequence + '_> {
        if self.bam_flags.is_unmapped() || self.cram_flags.sequence_is_missing() {
            Box::new(Bases(self.sequence))
        } else {
            Box::new(self.resolved_sequence())
        }
    }

    fn sequence_ref(&self) -> sam::alignment::record::SequenceRef<'_> {
        if self.bam_flags.is_unmapped() || self.cram_flags.sequence_is_missing() {
            sam::alignment::record::SequenceRef::Raw(self.sequence)
        } else {
            sam::alignment::record::SequenceRef::Sequence(self.sequence())
        }
    }

    fn quality_scores(&self) -> Box<dyn sam::alignment::record::QualityScores + '_> {
        if self.bam_flags.is_unmapped() || self.cram_flags.quality_scores_are_stored_as_array() {
            Box::new(Scores(self.quality_scores))
        } else {
            Box::new(QualityScores::new(self.features, self.read_length))
        }
    }

    fn quality_scores_ref(&self) -> sam::alignment::record::QualityScoresRef<'_> {
        if self.bam_flags.is_unmapped() || self.cram_flags.quality_scores_are_stored_as_array() {
            sam::alignment::record::QualityScoresRef::Raw(self.quality_scores)
        } else {
            sam::alignment::record::QualityScoresRef::QualityScores(Box::new(QualityScores::new(
                self.features,
                self.read_length,
            )))
        }
    }

    fn data(&self) -> Box<dyn sam::alignment::record::Data<'_> + '_> {
        if let Some(header) = self.header {
            Box::new(Data::new(header, self.data, self.read_group_id))
        } else {
            Box::new(EmptyData::new())
        }
    }

    fn alignment_span(&self) -> Option<io::Result<usize>> {
        self.alignment_span().map(Ok)
    }

    fn alignment_end(&self) -> Option<io::Result<Position>> {
        self.alignment_end().map(Ok)
    }
}

struct Bases<'c>(&'c [u8]);

impl sam::alignment::record::Sequence for Bases<'_> {
    fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn len(&self) -> usize {
        self.0.len()
    }

    fn get(&self, i: usize) -> Option<u8> {
        self.0.get(i).copied()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_> {
        Box::new(self.0.iter().copied())
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        dst.clear();
        dst.extend(self.0);
    }
}

struct Scores<'c>(&'c [u8]);

impl sam::alignment::record::QualityScores for Scores<'_> {
    fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn len(&self) -> usize {
        self.0.len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        Box::new(self.0.iter().copied().map(Ok))
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        dst.clear();
        dst.extend(self.0);
        Ok(())
    }
}

struct EmptyData<'c>(PhantomData<&'c ()>);

impl EmptyData<'_> {
    fn new() -> Self {
        Self(PhantomData)
    }
}

impl<'c> sam::alignment::record::Data<'c> for EmptyData<'c> {
    fn is_empty(&self) -> bool {
        true
    }

    fn get(
        &self,
        _tag: &Tag,
    ) -> Option<io::Result<sam::alignment::record::data::field::Value<'c>>> {
        None
    }

    fn iter(
        &self,
    ) -> Box<
        dyn Iterator<Item = io::Result<(Tag, sam::alignment::record::data::field::Value<'c>)>> + 'c,
    > {
        Box::new(iter::empty())
    }

    fn try_clone_into_vec(
        &self,
        dst: &mut Vec<(Tag, sam::alignment::record_buf::data::field::Value)>,
    ) -> io::Result<()> {
        dst.clear();
        Ok(())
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
            bam_flags: sam::alignment::record::Flags::empty(),
            read_length: 0,
            ..Default::default()
        };
        assert!(record.alignment_span().is_none());

        let record = Record {
            bam_flags: sam::alignment::record::Flags::empty(),
            read_length: 4,
            ..Default::default()
        };
        assert_eq!(record.alignment_span(), Some(4));

        let record = Record {
            bam_flags: sam::alignment::record::Flags::empty(),
            read_length: 20,
            alignment_span_delta: 1,
            ..Default::default()
        };
        assert_eq!(record.alignment_span(), Some(21));

        let record = Record {
            bam_flags: sam::alignment::record::Flags::empty(),
            read_length: 20,
            alignment_span_delta: -4,
            ..Default::default()
        };
        assert_eq!(record.alignment_span(), Some(16));
    }

    #[test]
    fn test_try_into_record_buf() -> io::Result<()> {
        use std::borrow::Cow;

        use sam::{alignment::RecordBuf, header::record::value::Map};

        let header = sam::Header::builder()
            .add_read_group("rg0", Map::default())
            .build();

        let fields = [
            (Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1)),
            (Tag::ALIGNMENT_HIT_COUNT, Value::Int32(2)),
            (
                Tag::READ_GROUP,
                Value::String(Cow::from("x".as_bytes().as_bstr())),
            ),
        ];

        let features = [
            Feature::Substitution {
                position: Position::try_from(2).unwrap(),
                code: 0b01,
            },
            Feature::Insertion {
                position: Position::try_from(3).unwrap(),
                bases: Cow::from(b"G"),
            },
            Feature::Deletion {
                position: Position::try_from(4).unwrap(),
                len: 2,
            },
        ];

        let mapped = Record {
            header: Some(&header),
            reference_sequence: Some(ReferenceSequence {
                start: Position::try_from(3).unwrap(),
                sequence: b"ACGTACGTACGT",
            }),
            bam_flags: sam::alignment::record::Flags::empty(),
            cram_flags: Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY,
            reference_sequence_id: Some(0),
            read_length: 5,
            alignment_start: Position::new(4),
            alignment_span_delta: 1,
            read_group_id: Some(0),
            name: Some(b"r0"),
            mate_reference_sequence_id: Some(0),
            mate_alignment_start: Position::new(9),
            template_length: 11,
            data: &fields,
            features: &features,
            mapping_quality: MappingQuality::new(8),
            quality_scores: &[1, 2, 3, 4, 5],
            ..Default::default()
        };

        let missing = Record {
            cram_flags: Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY | Flags::SEQUENCE_IS_MISSING,
            sequence: b"",
            quality_scores: &[],
            ..mapped.clone()
        };

        let unmapped = Record {
            sequence: b"NACGT",
            quality_scores: &[0, 1],
            ..Default::default()
        };

        let no_header = Record {
            header: None,
            ..mapped.clone()
        };

        for record in [&mapped, &missing, &unmapped, &no_header, &Record::default()] {
            assert_eq!(
                record.try_into_record_buf(&header)?,
                RecordBuf::try_from_alignment_record(&header, record)?
            );
        }

        Ok(())
    }
}
