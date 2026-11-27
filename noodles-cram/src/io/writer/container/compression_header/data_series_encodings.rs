use std::io::{self, Write};

use super::{write_byte_array_encoding, write_byte_encoding, write_integer_encoding};
use crate::{
    container::{
        block,
        compression_header::{
            DataSeriesEncodings, Encoding, PreservationMap,
            data_series_encodings::DataSeries,
            encoding::codec::{Byte, ByteArray, Integer},
        },
    },
    io::writer::{Record, collections::write_array, num::write_itf8},
};

pub(crate) fn write_data_series_encodings<W>(
    writer: &mut W,
    data_series_encodings: &DataSeriesEncodings,
) -> io::Result<()>
where
    W: Write,
{
    let buf = encode(data_series_encodings)?;
    write_array(writer, &buf)
}

fn encode(data_series_encodings: &DataSeriesEncodings) -> io::Result<Vec<u8>> {
    let mut buf = Vec::new();
    encode_inner(&mut buf, data_series_encodings)?;
    Ok(buf)
}

fn encode_inner<W>(writer: &mut W, data_series_encodings: &DataSeriesEncodings) -> io::Result<()>
where
    W: Write,
{
    let len = data_series_encodings_len(data_series_encodings);
    let n = i32::try_from(len).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    write_itf8(writer, n)?;

    write_encodings(writer, data_series_encodings)?;

    Ok(())
}

fn data_series_encodings_len(encodings: &DataSeriesEncodings) -> usize {
    fn count(n: &mut usize, is_some: bool) {
        if is_some {
            *n += 1;
        }
    }

    let mut n = 0;

    count(&mut n, encodings.bam_flags().is_some());
    count(&mut n, encodings.cram_flags().is_some());
    count(&mut n, encodings.reference_sequence_ids().is_some());
    count(&mut n, encodings.read_lengths().is_some());
    count(&mut n, encodings.alignment_starts().is_some());
    count(&mut n, encodings.read_group_ids().is_some());
    count(&mut n, encodings.names().is_some());
    count(&mut n, encodings.mate_flags().is_some());
    count(&mut n, encodings.mate_reference_sequence_ids().is_some());
    count(&mut n, encodings.mate_alignment_starts().is_some());
    count(&mut n, encodings.template_lengths().is_some());
    count(&mut n, encodings.mate_distances().is_some());
    count(&mut n, encodings.tag_set_ids().is_some());
    count(&mut n, encodings.feature_counts().is_some());
    count(&mut n, encodings.feature_codes().is_some());
    count(&mut n, encodings.feature_position_deltas().is_some());
    count(&mut n, encodings.deletion_lengths().is_some());
    count(&mut n, encodings.stretches_of_bases().is_some());
    count(&mut n, encodings.stretches_of_quality_scores().is_some());
    count(&mut n, encodings.base_substitution_codes().is_some());
    count(&mut n, encodings.insertion_bases().is_some());
    count(&mut n, encodings.reference_skip_lengths().is_some());
    count(&mut n, encodings.padding_lengths().is_some());
    count(&mut n, encodings.hard_clip_lengths().is_some());
    count(&mut n, encodings.soft_clip_bases().is_some());
    count(&mut n, encodings.mapping_qualities().is_some());
    count(&mut n, encodings.bases().is_some());
    count(&mut n, encodings.quality_scores().is_some());

    n
}

fn write_key<W>(writer: &mut W, key: DataSeries) -> io::Result<()>
where
    W: Write,
{
    let data = <[u8; 2]>::from(key);
    writer.write_all(&data)
}

#[rustfmt::skip]
fn write_encodings<W>(writer: &mut W, encodings: &DataSeriesEncodings) -> io::Result<()>
where
    W: Write,
{
    maybe_write_integer_encoding(writer, DataSeries::BamFlags, encodings.bam_flags())?;
    maybe_write_integer_encoding(writer, DataSeries::CramFlags, encodings.cram_flags())?;
    maybe_write_integer_encoding(writer, DataSeries::ReferenceSequenceIds, encodings.reference_sequence_ids())?;
    maybe_write_integer_encoding(writer, DataSeries::ReadLengths, encodings.read_lengths())?;
    maybe_write_integer_encoding(writer, DataSeries::AlignmentStarts, encodings.alignment_starts())?;
    maybe_write_integer_encoding(writer, DataSeries::ReadGroupIds, encodings.read_group_ids())?;
    maybe_write_byte_array_encoding(writer, DataSeries::Names, encodings.names())?;
    maybe_write_integer_encoding(writer, DataSeries::MateFlags, encodings.mate_flags())?;
    maybe_write_integer_encoding(writer, DataSeries::MateReferenceSequenceIds, encodings.mate_reference_sequence_ids())?;
    maybe_write_integer_encoding(writer, DataSeries::MateAlignmentStarts, encodings.mate_alignment_starts())?;
    maybe_write_integer_encoding(writer, DataSeries::TemplateLengths, encodings.template_lengths())?;
    maybe_write_integer_encoding(writer, DataSeries::MateDistances, encodings.mate_distances())?;
    maybe_write_integer_encoding(writer, DataSeries::TagSetIds, encodings.tag_set_ids())?;
    maybe_write_integer_encoding(writer, DataSeries::FeatureCounts, encodings.feature_counts())?;
    maybe_write_byte_encoding(writer, DataSeries::FeatureCodes, encodings.feature_codes())?;
    maybe_write_integer_encoding(writer, DataSeries::FeaturePositionDeltas, encodings.feature_position_deltas())?;
    maybe_write_integer_encoding(writer, DataSeries::DeletionLengths, encodings.deletion_lengths())?;
    maybe_write_byte_array_encoding(writer, DataSeries::StretchesOfBases, encodings.stretches_of_bases())?;
    maybe_write_byte_array_encoding(writer, DataSeries::StretchesOfQualityScores, encodings.stretches_of_quality_scores())?;
    maybe_write_byte_encoding(writer, DataSeries::BaseSubstitutionCodes, encodings.base_substitution_codes())?;
    maybe_write_byte_array_encoding(writer, DataSeries::InsertionBases, encodings.insertion_bases())?;
    maybe_write_integer_encoding(writer, DataSeries::ReferenceSkipLengths, encodings.reference_skip_lengths())?;
    maybe_write_integer_encoding(writer, DataSeries::PaddingLengths, encodings.padding_lengths())?;
    maybe_write_integer_encoding(writer, DataSeries::HardClipLengths, encodings.hard_clip_lengths())?;
    maybe_write_byte_array_encoding(writer, DataSeries::SoftClipBases, encodings.soft_clip_bases())?;
    maybe_write_integer_encoding(writer, DataSeries::MappingQualities, encodings.mapping_qualities())?;
    maybe_write_byte_encoding(writer, DataSeries::Bases, encodings.bases())?;
    maybe_write_byte_encoding(writer, DataSeries::QualityScores, encodings.quality_scores())?;

    Ok(())
}

fn maybe_write_byte_encoding<W>(
    writer: &mut W,
    key: DataSeries,
    encoding: Option<&Encoding<Byte>>,
) -> io::Result<()>
where
    W: Write,
{
    if let Some(encoding) = encoding {
        write_key(writer, key)?;
        write_byte_encoding(writer, encoding)?;
    }

    Ok(())
}

fn maybe_write_integer_encoding<W>(
    writer: &mut W,
    key: DataSeries,
    encoding: Option<&Encoding<Integer>>,
) -> io::Result<()>
where
    W: Write,
{
    if let Some(encoding) = encoding {
        write_key(writer, key)?;
        write_integer_encoding(writer, encoding)?;
    }

    Ok(())
}

fn maybe_write_byte_array_encoding<W>(
    writer: &mut W,
    key: DataSeries,
    encoding: Option<&Encoding<ByteArray>>,
) -> io::Result<()>
where
    W: Write,
{
    if let Some(encoding) = encoding {
        write_key(writer, key)?;
        write_byte_array_encoding(writer, encoding)?;
    }

    Ok(())
}

pub(super) fn build_data_series_encodings(
    preservation_map: &PreservationMap,
    records: &[Record],
) -> DataSeriesEncodings {
    const MISSING_READ_GROUP_ID: i32 = -1;
    const UNMAPPED_REFERENCE_SEQUENCE_ID: i32 = -1;
    const MISSING_POSITION: i32 = 0;
    const MISSING_MAPPING_QUALITY: u8 = 255;

    let mut encodings = DataSeriesEncodings::init();

    encodings.bam_flags = Some(build_integer_encoding(
        DataSeries::BamFlags,
        records
            .iter()
            .map(|r| Some(i32::from(u16::from(r.bam_flags)))),
    ));

    encodings.read_lengths = Some(build_integer_encoding(
        DataSeries::ReadLengths,
        records.iter().map(|r| i32::try_from(r.read_length).ok()),
    ));

    encodings.read_group_ids = Some(build_integer_encoding(
        DataSeries::ReadGroupIds,
        records.iter().map(|r| match r.read_group_id {
            Some(id) => i32::try_from(id).ok(),
            None => Some(MISSING_READ_GROUP_ID),
        }),
    ));

    encodings.mate_flags = Some(build_integer_encoding(
        DataSeries::MateFlags,
        records
            .iter()
            .map(|r| Some(i32::from(u8::from(r.mate_flags)))),
    ));

    encodings.mate_reference_sequence_ids = Some(build_integer_encoding(
        DataSeries::MateReferenceSequenceIds,
        records.iter().map(|r| match r.mate_reference_sequence_id {
            Some(id) => i32::try_from(id).ok(),
            None => Some(UNMAPPED_REFERENCE_SEQUENCE_ID),
        }),
    ));

    encodings.mate_alignment_starts = Some(build_integer_encoding(
        DataSeries::MateAlignmentStarts,
        records.iter().map(|r| match r.mate_alignment_start {
            Some(position) => i32::try_from(usize::from(position)).ok(),
            None => Some(MISSING_POSITION),
        }),
    ));

    encodings.template_lengths = Some(build_integer_encoding(
        DataSeries::TemplateLengths,
        records.iter().map(|r| Some(r.template_length)),
    ));

    if preservation_map.tag_sets().len() == 1 {
        encodings.tag_set_ids = Some(Encoding::new(Integer::Huffman {
            alphabet: vec![0],
            bit_lens: vec![0],
        }));
    }

    encodings.feature_counts = Some(build_integer_encoding(
        DataSeries::FeatureCounts,
        records
            .iter()
            .filter(|r| !r.bam_flags.is_unmapped())
            .map(|r| i32::try_from(r.features.len()).ok()),
    ));

    encodings.mapping_qualities = Some(build_integer_encoding(
        DataSeries::MappingQualities,
        records
            .iter()
            .filter(|r| !r.bam_flags.is_unmapped())
            .map(|r| {
                Some(i32::from(
                    r.mapping_quality
                        .map(u8::from)
                        .unwrap_or(MISSING_MAPPING_QUALITY),
                ))
            }),
    ));

    encodings
}

fn build_integer_encoding<I>(data_series: DataSeries, mut values: I) -> Encoding<Integer>
where
    I: Iterator<Item = Option<i32>>,
{
    if let Some(Some(n)) = values.next()
        && values.all(|m| m == Some(n))
    {
        Encoding::new(Integer::Huffman {
            alphabet: vec![n],
            bit_lens: vec![0],
        })
    } else {
        Encoding::new(Integer::External {
            block_content_id: block::ContentId::from(data_series),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_data_series_encodings_len() {
        let encodings = DataSeriesEncodings::default();
        assert_eq!(data_series_encodings_len(&encodings), 0);

        let encodings = DataSeriesEncodings::init();
        assert_eq!(data_series_encodings_len(&encodings), 28);

        let encodings = DataSeriesEncodings {
            bam_flags: Some(Encoding::new(Integer::External {
                block_content_id: 1,
            })),
            cram_flags: Some(Encoding::new(Integer::External {
                block_content_id: 2,
            })),
            read_lengths: Some(Encoding::new(Integer::External {
                block_content_id: 4,
            })),
            alignment_starts: Some(Encoding::new(Integer::External {
                block_content_id: 5,
            })),
            read_group_ids: Some(Encoding::new(Integer::External {
                block_content_id: 6,
            })),
            tag_set_ids: Some(Encoding::new(Integer::External {
                block_content_id: 13,
            })),
            ..Default::default()
        };

        assert_eq!(data_series_encodings_len(&encodings), 6);
    }

    #[test]
    fn test_build_integer_encoding() {
        const DATA_SERIES: DataSeries = DataSeries::BamFlags;

        fn external() -> Encoding<Integer> {
            Encoding::new(Integer::External {
                block_content_id: block::ContentId::from(DATA_SERIES),
            })
        }

        fn constant(n: i32) -> Encoding<Integer> {
            Encoding::new(Integer::Huffman {
                alphabet: vec![n],
                bit_lens: vec![0],
            })
        }

        assert_eq!(
            build_integer_encoding(DATA_SERIES, [].into_iter()),
            external()
        );
        assert_eq!(
            build_integer_encoding(DATA_SERIES, [Some(8)].into_iter()),
            constant(8)
        );
        assert_eq!(
            build_integer_encoding(DATA_SERIES, [Some(8), Some(8)].into_iter()),
            constant(8)
        );
        assert_eq!(
            build_integer_encoding(DATA_SERIES, [Some(8), Some(13)].into_iter()),
            external()
        );
        assert_eq!(
            build_integer_encoding(DATA_SERIES, [None].into_iter()),
            external()
        );
        assert_eq!(
            build_integer_encoding(DATA_SERIES, [Some(8), None].into_iter()),
            external()
        );
    }
}
