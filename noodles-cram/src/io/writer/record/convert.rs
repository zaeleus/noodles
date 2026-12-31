use std::io;

use bstr::{BStr, ByteVec};
use noodles_core::Position;
use noodles_fasta as fasta;
use noodles_sam::{
    self as sam,
    alignment::{
        record::{
            QualityScores as _, Sequence as _,
            data::field::{Tag, Value},
        },
        record_buf::{QualityScores, Sequence, data::field::Value as ValueBuf},
    },
};

use super::{Feature, Record};
use crate::{
    container::compression_header::preservation_map::substitution_matrix::Base,
    io::writer::Context,
    record::{Flags, MateFlags},
};

impl Record {
    pub fn try_clone_from_alignment_record<R>(
        &mut self,
        ctx: &mut Context,
        header: &sam::Header,
        record: &R,
    ) -> io::Result<()>
    where
        R: sam::alignment::Record + ?Sized,
    {
        let bam_flags = record.flags()?;
        let mut cram_flags = Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY;

        let src_sequence = record.sequence();
        let read_length = src_sequence.len();

        if src_sequence.is_empty() {
            cram_flags.insert(Flags::SEQUENCE_IS_MISSING);
            self.sequence.as_mut().clear();
        } else {
            src_sequence.clone_into_vec(self.sequence.as_mut());
        }

        let src_quality_scores = record.quality_scores();

        if src_quality_scores.is_empty() {
            self.quality_scores.as_mut().clear();
        } else {
            if bam_flags.is_unmapped() {
                cram_flags.insert(Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY);
            }

            src_quality_scores.try_clone_into_vec(self.quality_scores.as_mut())?;
        }

        let reference_sequence_id = record.reference_sequence_id(header).transpose()?;
        let alignment_start = record.alignment_start().transpose()?;

        self.alignment_span_delta =
            if let (Some(id), Some(start)) = (reference_sequence_id, alignment_start) {
                let reference_sequence = ctx.get_reference_sequence(header, id)?;

                cigar_to_features(
                    &record.cigar(),
                    reference_sequence,
                    cram_flags,
                    start,
                    &self.sequence,
                    &self.quality_scores,
                    &mut self.features,
                )?
            } else {
                self.features.clear();
                0
            };

        let data = record.data();
        let read_group_name = get_filtered_data(&data, &mut self.data)?;

        self.read_group_id = read_group_name
            .map(|name| get_read_group_id(header, name))
            .transpose()?;

        let name = self.name.take();

        if let Some(src_name) = record.name() {
            self.name = if let Some(mut dst_name) = name {
                dst_name.clear();
                dst_name.push_str(src_name);
                Some(dst_name)
            } else {
                Some(src_name.into())
            }
        }

        self.bam_flags = bam_flags;
        self.cram_flags = cram_flags;
        self.reference_sequence_id = reference_sequence_id;
        self.read_length = read_length;
        self.alignment_start = alignment_start;
        self.mate_flags = MateFlags::default();
        self.mate_reference_sequence_id = record.mate_reference_sequence_id(header).transpose()?;
        self.mate_alignment_start = record.mate_alignment_start().transpose()?;
        self.template_length = record.template_length()?;
        self.mate_distance = None;
        self.tag_set_id = 0;
        self.mapping_quality = record.mapping_quality().transpose()?;

        Ok(())
    }
}

fn get_read_group_id(header: &sam::Header, read_group_name: &BStr) -> io::Result<usize> {
    header
        .read_groups()
        .get_index_of(read_group_name)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid read group name"))
}

fn cigar_to_features<C>(
    cigar: &C,
    reference_sequence: &fasta::repository::Sequence,
    flags: Flags,
    alignment_start: Position,
    sequence: &Sequence,
    quality_scores: &QualityScores,
    features: &mut Vec<Feature>,
) -> io::Result<isize>
where
    C: sam::alignment::record::Cigar,
{
    use noodles_sam::alignment::record::cigar::op::Kind;

    features.clear();

    let mut reference_position = alignment_start;
    let mut read_position = Position::MIN;

    for result in cigar.iter() {
        let op = result?;

        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                // Read bases past the end of the reference sequence are stored as read bases.
                let reference_len = reference_sequence
                    .len()
                    .saturating_sub(usize::from(reference_position) - 1)
                    .min(op.len());

                if op.len() == 1 && reference_len == 0 {
                    if !flags.quality_scores_are_stored_as_array() {
                        features.push(Feature::QualityScore {
                            position: read_position,
                            quality_score: quality_scores[read_position],
                        });
                    }

                    features.push(Feature::Bases {
                        position: read_position,
                        bases: vec![sequence[read_position]],
                    });
                } else if op.len() == 1 {
                    let raw_reference_base = reference_sequence[reference_position];
                    let raw_read_base = sequence[read_position];

                    let quality_score = quality_scores[read_position];

                    if !flags.quality_scores_are_stored_as_array() {
                        features.push(Feature::QualityScore {
                            position: read_position,
                            quality_score,
                        });
                    }

                    if raw_reference_base != raw_read_base
                        && !raw_reference_base.eq_ignore_ascii_case(&raw_read_base)
                    {
                        let feature = if let (Ok(reference_base), Ok(read_base)) = (
                            Base::try_from(raw_reference_base),
                            Base::try_from(raw_read_base),
                        ) {
                            Feature::Substitution {
                                position: read_position,
                                reference_base,
                                read_base,
                            }
                        } else {
                            Feature::ReadBase {
                                position: read_position,
                                base: raw_read_base,
                                quality_score,
                            }
                        };

                        features.push(feature);
                    }
                } else {
                    let read_end = read_position
                        .checked_add(op.len())
                        .expect("attempt to add with overflow");

                    if !flags.quality_scores_are_stored_as_array() {
                        let quality_scores = quality_scores[read_position..read_end].to_vec();

                        features.push(Feature::Scores {
                            position: read_position,
                            quality_scores,
                        });
                    }

                    let reference_end = reference_position
                        .checked_add(reference_len)
                        .expect("attempt to add with overflow");

                    let reference_bases = &reference_sequence[reference_position..reference_end];

                    let read_bases_end = read_position
                        .checked_add(reference_len)
                        .expect("attempt to add with overflow");

                    let read_bases = &sequence[read_position..read_bases_end];

                    if reference_bases != read_bases {
                        for (i, (&raw_reference_base, &raw_read_base)) in
                            reference_bases.iter().zip(read_bases).enumerate()
                        {
                            if raw_reference_base != raw_read_base
                                && !raw_reference_base.eq_ignore_ascii_case(&raw_read_base)
                            {
                                let position = read_position
                                    .checked_add(i)
                                    .expect("attempt to add with overflow");

                                let feature = if let (Ok(reference_base), Ok(read_base)) = (
                                    Base::try_from(raw_reference_base),
                                    Base::try_from(raw_read_base),
                                ) {
                                    Feature::Substitution {
                                        position,
                                        reference_base,
                                        read_base,
                                    }
                                } else {
                                    let quality_score = quality_scores[position];

                                    Feature::ReadBase {
                                        position,
                                        base: raw_read_base,
                                        quality_score,
                                    }
                                };

                                features.push(feature);
                            }
                        }
                    }

                    if reference_len < op.len() {
                        let position = read_bases_end;

                        features.push(Feature::Bases {
                            position,
                            bases: sequence[position..read_end].to_vec(),
                        });
                    }
                }
            }
            Kind::Insertion => {
                if op.len() == 1 {
                    let base = sequence[read_position];
                    features.push(Feature::InsertBase {
                        position: read_position,
                        base,
                    });

                    if !flags.quality_scores_are_stored_as_array() {
                        let quality_score = quality_scores[read_position];

                        features.push(Feature::QualityScore {
                            position: read_position,
                            quality_score,
                        });
                    }
                } else {
                    let end = read_position
                        .checked_add(op.len())
                        .expect("attempt to add with overflow");

                    let bases = sequence[read_position..end].to_vec();
                    features.push(Feature::Insertion {
                        position: read_position,
                        bases,
                    });

                    if !flags.quality_scores_are_stored_as_array() {
                        let quality_scores = quality_scores[read_position..end].to_vec();

                        features.push(Feature::Scores {
                            position: read_position,
                            quality_scores,
                        });
                    }
                }
            }
            Kind::Deletion => features.push(Feature::Deletion {
                position: read_position,
                len: op.len(),
            }),
            Kind::Skip => features.push(Feature::ReferenceSkip {
                position: read_position,
                len: op.len(),
            }),
            Kind::SoftClip => {
                let end = read_position
                    .checked_add(op.len())
                    .expect("attempt to add with overflow");

                let bases = &sequence[read_position..end];

                features.push(Feature::SoftClip {
                    position: read_position,
                    bases: bases.to_vec(),
                });

                if !flags.quality_scores_are_stored_as_array() {
                    if bases.len() == 1 {
                        let quality_score = quality_scores[read_position];

                        features.push(Feature::QualityScore {
                            position: read_position,
                            quality_score,
                        });
                    } else {
                        let quality_scores = quality_scores[read_position..end].to_vec();

                        features.push(Feature::Scores {
                            position: read_position,
                            quality_scores,
                        });
                    }
                }
            }
            Kind::HardClip => features.push(Feature::HardClip {
                position: read_position,
                len: op.len(),
            }),
            Kind::Pad => features.push(Feature::Padding {
                position: read_position,
                len: op.len(),
            }),
        }

        if op.kind().consumes_reference() {
            reference_position = reference_position
                .checked_add(op.len())
                .expect("attempt to add with overflow");
        }

        if op.kind().consumes_read() {
            read_position = read_position
                .checked_add(op.len())
                .expect("attempt to add with overflow");
        }
    }

    let reference_len = usize::from(reference_position) - usize::from(alignment_start);
    let read_len = usize::from(read_position) - usize::from(Position::MIN);

    let alignment_span_delta = isize::try_from(reference_len)
        .and_then(|n| isize::try_from(read_len).map(|m| n - m))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    Ok(alignment_span_delta)
}

fn get_filtered_data<'r, D>(
    data: &D,
    data_buf: &mut Vec<(Tag, ValueBuf)>,
) -> io::Result<Option<&'r BStr>>
where
    D: sam::alignment::record::Data<'r>,
{
    data_buf.clear();

    let mut read_group_name = None;

    for result in data.iter() {
        let (tag, value) = result?;

        if tag == Tag::READ_GROUP {
            let Value::String(s) = value else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid read group field value",
                ));
            };

            read_group_name = Some(s);
        } else {
            data_buf.push((tag, value.try_into()?));
        }
    }

    Ok(read_group_name)
}

#[cfg(test)]
mod tests {
    use bstr::ByteSlice;
    use noodles_sam::alignment::{
        record::cigar::{Op, op::Kind},
        record_buf::Cigar,
    };

    use super::*;

    #[test]
    fn test_get_read_group_id() -> io::Result<()> {
        let read_group_name = b"rg0".as_bstr();

        let header = sam::Header::builder()
            .add_read_group(read_group_name, Default::default())
            .build();
        assert_eq!(get_read_group_id(&header, read_group_name)?, 0);

        let header = sam::Header::default();
        assert!(matches!(
            get_read_group_id(&header, read_group_name),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_cigar_to_features() -> Result<(), Box<dyn std::error::Error>> {
        let reference_sequence = fasta::repository::Sequence::from(&b"ACGT"[..]);

        let flags = Flags::default();
        let alignment_start = Position::MIN;

        let cigar: Cigar = [Op::new(Kind::Match, 1)].into_iter().collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::QualityScore {
            position: Position::try_from(1)?,
            quality_score: 45,
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 1)].into_iter().collect();
        let sequence = Sequence::from(b"C");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::QualityScore {
                position: Position::try_from(1)?,
                quality_score: 45,
            },
            Feature::Substitution {
                position: Position::try_from(1)?,
                reference_base: Base::A,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 2)].into_iter().collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::Scores {
            position: Position::try_from(1)?,
            quality_scores: vec![45, 35],
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 2)].into_iter().collect();
        let sequence = Sequence::from(b"AT");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::Scores {
                position: Position::try_from(1)?,
                quality_scores: vec![45, 35],
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::C,
                read_base: Base::T,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Insertion, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::InsertBase {
                position: Position::try_from(1)?,
                base: b'A',
            },
            Feature::QualityScore {
                position: Position::try_from(1)?,
                quality_score: 45,
            },
            Feature::QualityScore {
                position: Position::try_from(2)?,
                quality_score: 35,
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::A,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -1));

        let cigar: Cigar = [Op::new(Kind::Insertion, 2), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"ACG");
        let quality_scores = [45, 35, 43].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::Insertion {
                position: Position::try_from(1)?,
                bases: vec![b'A', b'C'],
            },
            Feature::Scores {
                position: Position::try_from(1)?,
                quality_scores: vec![45, 35],
            },
            Feature::QualityScore {
                position: Position::try_from(3)?,
                quality_score: 43,
            },
            Feature::Substitution {
                position: Position::try_from(3)?,
                reference_base: Base::A,
                read_base: Base::G,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -2));

        let cigar: Cigar = [Op::new(Kind::Deletion, 1), Op::new(Kind::Match, 2)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::Deletion {
                position: Position::try_from(1)?,
                len: 1,
            },
            Feature::Scores {
                position: Position::try_from(1)?,
                quality_scores: vec![45, 35],
            },
            Feature::Substitution {
                position: Position::try_from(1)?,
                reference_base: Base::C,
                read_base: Base::A,
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::G,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 1));

        let cigar: Cigar = [Op::new(Kind::Skip, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::ReferenceSkip {
                position: Position::try_from(1)?,
                len: 1,
            },
            Feature::QualityScore {
                position: Position::try_from(1)?,
                quality_score: 45,
            },
            Feature::Substitution {
                position: Position::try_from(1)?,
                reference_base: Base::C,
                read_base: Base::A,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 1));

        let cigar: Cigar = [Op::new(Kind::SoftClip, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::SoftClip {
                position: Position::try_from(1)?,
                bases: vec![b'A'],
            },
            Feature::QualityScore {
                position: Position::try_from(1)?,
                quality_score: 45,
            },
            Feature::QualityScore {
                position: Position::try_from(2)?,
                quality_score: 35,
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::A,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -1));

        let cigar: Cigar = [Op::new(Kind::SoftClip, 2), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"ACG");
        let quality_scores = [45, 35, 43].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::SoftClip {
                position: Position::try_from(1)?,
                bases: vec![b'A', b'C'],
            },
            Feature::Scores {
                position: Position::try_from(1)?,
                quality_scores: vec![45, 35],
            },
            Feature::QualityScore {
                position: Position::try_from(3)?,
                quality_score: 43,
            },
            Feature::Substitution {
                position: Position::try_from(3)?,
                reference_base: Base::A,
                read_base: Base::G,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -2));

        let cigar: Cigar = [Op::new(Kind::HardClip, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::HardClip {
                position: Position::try_from(1)?,
                len: 1,
            },
            Feature::QualityScore {
                position: Position::try_from(1)?,
                quality_score: 45,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Pad, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::Padding {
                position: Position::try_from(1)?,
                len: 1,
            },
            Feature::QualityScore {
                position: Position::try_from(1)?,
                quality_score: 45,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        Ok(())
    }

    #[test]
    fn test_cigar_to_features_with_bases_past_the_reference_end()
    -> Result<(), Box<dyn std::error::Error>> {
        let reference_sequence = fasta::repository::Sequence::from(&b"ACGT"[..]);
        let flags = Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY;

        // 3:4M GTAC: the last 2 bases are past the end.
        let cigar: Cigar = [Op::new(Kind::Match, 4)].into_iter().collect();
        let sequence = Sequence::from(b"GTAC");
        let quality_scores = [10, 20, 30, 40].into_iter().collect();
        let mut actual = Vec::new();
        cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            Position::try_from(3)?,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::Bases {
            position: Position::try_from(3)?,
            bases: b"AC".to_vec(),
        }];
        assert_eq!(actual, expected);

        // 5:1M A: the only base is past the end.
        let cigar: Cigar = [Op::new(Kind::Match, 1)].into_iter().collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [10].into_iter().collect();
        let mut actual = Vec::new();
        cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            Position::try_from(5)?,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::Bases {
            position: Position::MIN,
            bases: b"A".to_vec(),
        }];
        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_cigar_to_features_with_quality_scores_stored_as_array()
    -> Result<(), Box<dyn std::error::Error>> {
        let reference_sequence = fasta::repository::Sequence::from(&b"ACGT"[..]);

        let flags = Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY;
        let alignment_start = Position::MIN;

        let cigar: Cigar = [Op::new(Kind::Match, 1)].into_iter().collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 1)].into_iter().collect();
        let sequence = Sequence::from(b"C");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::Substitution {
            position: Position::try_from(1)?,
            reference_base: Base::A,
            read_base: Base::C,
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 2)].into_iter().collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 2)].into_iter().collect();
        let sequence = Sequence::from(b"AT");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::Substitution {
            position: Position::try_from(2)?,
            reference_base: Base::C,
            read_base: Base::T,
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Match, 2)].into_iter().collect();
        let sequence = Sequence::from(b"AR");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::ReadBase {
            position: Position::try_from(2)?,
            base: b'R',
            quality_score: 35,
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Insertion, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::InsertBase {
                position: Position::try_from(1)?,
                base: b'A',
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::A,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -1));

        let cigar: Cigar = [Op::new(Kind::Insertion, 2), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"ACG");
        let quality_scores = [45, 35, 43].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::Insertion {
                position: Position::try_from(1)?,
                bases: vec![b'A', b'C'],
            },
            Feature::Substitution {
                position: Position::try_from(3)?,
                reference_base: Base::A,
                read_base: Base::G,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -2));

        let cigar: Cigar = [Op::new(Kind::Deletion, 1), Op::new(Kind::Match, 2)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::Deletion {
                position: Position::try_from(1)?,
                len: 1,
            },
            Feature::Substitution {
                position: Position::try_from(1)?,
                reference_base: Base::C,
                read_base: Base::A,
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::G,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 1));

        let cigar: Cigar = [Op::new(Kind::Skip, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::ReferenceSkip {
                position: Position::try_from(1)?,
                len: 1,
            },
            Feature::Substitution {
                position: Position::try_from(1)?,
                reference_base: Base::C,
                read_base: Base::A,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 1));

        let cigar: Cigar = [Op::new(Kind::SoftClip, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"AC");
        let quality_scores = [45, 35].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::SoftClip {
                position: Position::try_from(1)?,
                bases: vec![b'A'],
            },
            Feature::Substitution {
                position: Position::try_from(2)?,
                reference_base: Base::A,
                read_base: Base::C,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -1));

        let cigar: Cigar = [Op::new(Kind::SoftClip, 2), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"ACG");
        let quality_scores = [45, 35, 43].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![
            Feature::SoftClip {
                position: Position::try_from(1)?,
                bases: vec![b'A', b'C'],
            },
            Feature::Substitution {
                position: Position::try_from(3)?,
                reference_base: Base::A,
                read_base: Base::G,
            },
        ];
        assert_eq!((actual, actual_alignment_span_delta), (expected, -2));

        let cigar: Cigar = [Op::new(Kind::HardClip, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::HardClip {
            position: Position::try_from(1)?,
            len: 1,
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        let cigar: Cigar = [Op::new(Kind::Pad, 1), Op::new(Kind::Match, 1)]
            .into_iter()
            .collect();
        let sequence = Sequence::from(b"A");
        let quality_scores = [45].into_iter().collect();
        let mut actual = Vec::new();
        let actual_alignment_span_delta = cigar_to_features(
            &cigar,
            &reference_sequence,
            flags,
            alignment_start,
            &sequence,
            &quality_scores,
            &mut actual,
        )?;
        let expected = vec![Feature::Padding {
            position: Position::try_from(1)?,
            len: 1,
        }];
        assert_eq!((actual, actual_alignment_span_delta), (expected, 0));

        Ok(())
    }

    #[test]
    fn test_get_filtered_data() -> io::Result<()> {
        use noodles_sam::alignment::record_buf::{Data as DataBuf, data::field::Value as ValueBuf};

        let data = DataBuf::default();
        let mut actual_data_buf = Vec::new();
        let actual_read_group = get_filtered_data(&&data, &mut actual_data_buf)?;
        assert!(actual_data_buf.is_empty());
        assert!(actual_read_group.is_none());

        let co = (Tag::COMMENT, ValueBuf::from("ndls"));
        let data: DataBuf = [co.clone()].into_iter().collect();
        let mut actual_data_buf = Vec::new();
        let actual_read_group = get_filtered_data(&&data, &mut actual_data_buf)?;
        assert_eq!(actual_data_buf, [(Tag::COMMENT, ValueBuf::from("ndls"))]);
        assert!(actual_read_group.is_none());

        let rg = (Tag::READ_GROUP, ValueBuf::from("rg0"));
        let data: DataBuf = [co, rg].into_iter().collect();
        let mut actual_data_buf = Vec::new();
        let actual_read_group = get_filtered_data(&&data, &mut actual_data_buf)?;
        assert_eq!(actual_data_buf, [(Tag::COMMENT, ValueBuf::from("ndls"))]);
        assert_eq!(actual_read_group, Some(b"rg0".as_bstr()));

        Ok(())
    }
}
