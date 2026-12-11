mod header;
pub mod writer;

use std::{collections::HashMap, io};

use noodles_core::Position;
use noodles_fasta as fasta;
use noodles_sam as sam;

pub use self::header::write_header;
use self::writer::{ExternalDataWriters, Writer};
use crate::{
    calculate_normalized_sequence_digest,
    codecs::{Encoder, Encoders},
    container::{
        BlockContentEncoderMap, CompressionHeader, ReferenceSequenceContext,
        block::{self, CompressionMethod, ContentType},
        slice::Header,
    },
    io::{
        BitWriter,
        writer::{Context, Record, container::block::Block},
    },
    record::Flags,
};

pub struct Slice {
    pub header: Header,
    pub core_data_block: Block,
    pub external_data_blocks: Vec<Block>,
}

pub(super) fn build_slice(
    ctx: &Context,
    encoders: &mut Encoders,
    header: &sam::Header,
    record_counter: u64,
    compression_header: &CompressionHeader,
    records: &mut [Record],
) -> io::Result<Slice> {
    let reference_sequence_context = get_reference_sequence_context(records);

    set_mates(records);

    let (core_data_buf, external_data_bufs) =
        write_records(compression_header, reference_sequence_context, records)?;

    let (core_data_block, external_data_blocks) = build_blocks(
        &ctx.block_content_encoder_map,
        encoders,
        records,
        core_data_buf,
        external_data_bufs,
    )?;

    let mut block_content_ids = vec![core_data_block.content_id];
    block_content_ids.extend(external_data_blocks.iter().map(|block| block.content_id));

    let reference_md5 = calculate_reference_sequence_md5(
        &ctx.reference_sequence_repository,
        header,
        reference_sequence_context,
    )?;

    let header = Header {
        reference_sequence_context,
        record_count: records.len(),
        record_counter,
        block_count: block_content_ids.len(),
        block_content_ids,
        embedded_reference_bases_block_content_id: None,
        reference_md5,
        optional_tags: Vec::new(),
    };

    Ok(Slice {
        header,
        core_data_block,
        external_data_blocks,
    })
}

fn get_reference_sequence_context(records: &[Record]) -> ReferenceSequenceContext {
    assert!(!records.is_empty());

    let record = &records[0];
    let mut reference_sequence_context = match (
        record.reference_sequence_id,
        record.alignment_start,
        record.alignment_end(),
    ) {
        (Some(id), Some(start), Some(end)) => ReferenceSequenceContext::some(id, start, end),
        _ => ReferenceSequenceContext::None,
    };

    for record in records.iter().skip(1) {
        reference_sequence_context.update(
            record.reference_sequence_id,
            record.alignment_start,
            record.alignment_end(),
        );
    }

    reference_sequence_context
}

fn set_mates(records: &mut [Record]) {
    assert!(!records.is_empty());

    for record in records.iter_mut() {
        set_detached(record);
    }

    let chain = build_mate_chain(records);

    for (i, j) in chain {
        let mid = i + 1;
        let (left, right) = records.split_at_mut(mid);

        let record = &mut left[i];
        let mate = &mut right[j - mid];

        set_downstream_mate(i, record, j, mate);
    }
}

fn build_mate_chain(records: &[Record]) -> Vec<(usize, usize)> {
    let mut groups: HashMap<&[u8], Vec<usize>> = HashMap::new();

    for (i, record) in records.iter().enumerate() {
        let flags = record.bam_flags;

        if flags.is_segmented()
            && !flags.is_secondary()
            && !flags.is_supplementary()
            && let Some(name) = &record.name
        {
            let indices = groups.entry(name).or_default();
            indices.push(i);
        }
    }

    let mut chain = Vec::new();

    for indices in groups.into_values() {
        if indices.len() < 2 || !can_attach_mates(records, &indices) {
            continue;
        }

        for window in indices.windows(2) {
            chain.push((window[0], window[1]));
        }
    }

    chain
}

fn can_attach_mates(records: &[Record], indices: &[usize]) -> bool {
    let pairs = indices
        .iter()
        .copied()
        .zip(indices.iter().copied().cycle().skip(1));

    for (i, j) in pairs {
        if !is_matching_mate(&records[i], &records[j]) {
            return false;
        }
    }

    let segments = indices.iter().map(|&i| &records[i]);
    let span = calculate_template_span(segments);

    indices.iter().all(|&i| {
        let record = &records[i];
        let expected_template_length = span.map_or(0, |s| s.signed(record));
        record.template_length == expected_template_length
    })
}

fn is_matching_mate(record: &Record, mate: &Record) -> bool {
    record.bam_flags.is_mate_reverse_complemented() == mate.bam_flags.is_reverse_complemented()
        && record.bam_flags.is_mate_unmapped() == mate.bam_flags.is_unmapped()
        && record.mate_reference_sequence_id == mate.reference_sequence_id
        && record.mate_alignment_start == mate.alignment_start
}

fn set_downstream_mate(i: usize, record: &mut Record, j: usize, mate: &mut Record) {
    record.mate_distance = Some(j - i - 1);
    record.cram_flags.remove(Flags::IS_DETACHED);
    record.cram_flags.insert(Flags::MATE_IS_DOWNSTREAM);
    mate.cram_flags.remove(Flags::IS_DETACHED);
}

fn set_detached(record: &mut Record) {
    record.cram_flags.insert(Flags::IS_DETACHED);
}

#[derive(Clone, Copy, Debug)]
struct TemplateSpan {
    min_start: Position,
    min_start_count: usize,
    max_end: Position,
    max_end_count: usize,
    len: i32,
}

impl TemplateSpan {
    fn signed(&self, record: &Record) -> i32 {
        let is_positive = match (record.alignment_start, record.alignment_end()) {
            (Some(start), Some(end)) if start == self.min_start => {
                if self.min_start_count == 1 || end < self.max_end {
                    true
                } else if self.max_end_count > 1 {
                    record.bam_flags.is_first_segment()
                } else {
                    false
                }
            }
            _ => false,
        };

        if is_positive { self.len } else { -self.len }
    }
}

// _Sequence Alignment/Map Format Specification_ (2025-08-12) § 1.4.9 "TLEN"
fn calculate_template_span<'r, I>(records: I) -> Option<TemplateSpan>
where
    I: IntoIterator<Item = &'r Record>,
{
    let mut iter = records.into_iter();

    let first_record = iter.next()?;

    if first_record.bam_flags.is_unmapped() {
        return None;
    }

    let reference_sequence_id = first_record.reference_sequence_id?;

    let mut min_start = first_record.alignment_start?;
    let mut min_start_count = 1;

    let mut max_end = first_record.alignment_end()?;
    let mut max_end_count = 1;

    for record in iter {
        if record.bam_flags.is_unmapped()
            || record.reference_sequence_id != Some(reference_sequence_id)
        {
            return None;
        }

        let start = record.alignment_start?;
        let end = record.alignment_end()?;

        if start < min_start {
            min_start = start;
            min_start_count = 1;
        } else if start == min_start {
            min_start_count += 1;
        }

        if end > max_end {
            max_end = end;
            max_end_count = 1;
        } else if end == max_end {
            max_end_count += 1;
        }
    }

    // "...the absolute value of TLEN equals the distance between the mapped end of the template
    // and the mapped start of the template, inclusively..."
    let n = usize::from(min_start).abs_diff(usize::from(max_end)) + 1;
    let len = i32::try_from(n).expect("invalid template length");

    Some(TemplateSpan {
        min_start,
        min_start_count,
        max_end,
        max_end_count,
        len,
    })
}

#[allow(clippy::type_complexity)]
fn write_records(
    compression_header: &CompressionHeader,
    reference_sequence_context: ReferenceSequenceContext,
    records: &[Record],
) -> io::Result<(Vec<u8>, Vec<(block::ContentId, Vec<u8>)>)> {
    use crate::container::compression_header::data_series_encodings::data_series::STANDARD_DATA_SERIES;

    let mut core_data_writer = BitWriter::default();
    let mut external_data_writers = ExternalDataWriters::new();

    for data_series in STANDARD_DATA_SERIES {
        let block_content_id = block::ContentId::from(*data_series);
        external_data_writers.insert(block_content_id, Vec::new());
    }

    // Sorted, so the block order does not depend on the `HashMap` hasher seed.
    let mut tag_block_content_ids: Vec<_> = compression_header.tag_encodings.keys().collect();
    tag_block_content_ids.sort_unstable();

    for block_content_id in tag_block_content_ids {
        external_data_writers.insert(*block_content_id, Vec::new());
    }

    let mut writer = Writer::new(
        compression_header,
        &mut core_data_writer,
        &mut external_data_writers,
        reference_sequence_context,
    )?;

    for record in records {
        writer.write_record(record)?;
    }

    Ok((
        core_data_writer.finish()?,
        external_data_writers.into_iter().collect(),
    ))
}

fn build_blocks(
    block_content_encoder_map: &BlockContentEncoderMap,
    encoders: &mut Encoders,
    records: &[Record],
    core_data_buf: Vec<u8>,
    external_data_bufs: Vec<(block::ContentId, Vec<u8>)>,
) -> io::Result<(Block, Vec<Block>)> {
    const CORE_DATA_BLOCK_CONTENT_ID: block::ContentId = 0;

    let core_data_block = Block::encode(
        encoders,
        ContentType::CoreData,
        CORE_DATA_BLOCK_CONTENT_ID,
        block_content_encoder_map.core_data_encoder(),
        &core_data_buf,
    )?;

    let mut all_quality_scores_stored_as_arrays = true;

    for record in records.iter() {
        all_quality_scores_stored_as_arrays = all_quality_scores_stored_as_arrays
            && record.cram_flags.quality_scores_are_stored_as_array();
    }

    let external_data_blocks = external_data_bufs
        .into_iter()
        .filter(|(_, buf)| !buf.is_empty())
        .map(|(block_content_id, buf)| {
            encode_block(
                block_content_encoder_map,
                encoders,
                records,
                all_quality_scores_stored_as_arrays,
                block_content_id,
                &buf,
            )
        })
        .collect::<io::Result<_>>()?;

    Ok((core_data_block, external_data_blocks))
}

fn encode_block(
    block_content_encoder_map: &BlockContentEncoderMap,
    encoders: &mut Encoders,
    records: &[Record],
    all_quality_scores_stored_as_arrays: bool,
    block_content_id: block::ContentId,
    src: &[u8],
) -> io::Result<Block> {
    use crate::codecs::fqzcomp;

    let content_type = ContentType::ExternalData;

    if let Some(encoder) = block_content_encoder_map.get_data_series_encoder(block_content_id) {
        match encoder {
            Some(Encoder::Fqzcomp) => {
                if all_quality_scores_stored_as_arrays {
                    let lens: Vec<_> = records.iter().map(|r| r.read_length).collect();
                    let data = fqzcomp::encode(&lens, src)?;

                    let (compression_method, buf) = if data.len() < src.len() {
                        (CompressionMethod::Fqzcomp, data)
                    } else {
                        (CompressionMethod::None, src.to_vec())
                    };

                    Ok(Block {
                        compression_method,
                        content_type,
                        content_id: block_content_id,
                        uncompressed_size: src.len(),
                        src: buf,
                    })
                } else {
                    Block::encode(
                        encoders,
                        ContentType::ExternalData,
                        block_content_id,
                        block_content_encoder_map.default_encoder(),
                        src,
                    )
                }
            }
            _ => Block::encode(
                encoders,
                ContentType::ExternalData,
                block_content_id,
                encoder,
                src,
            ),
        }
    } else if let Some(encoder) =
        block_content_encoder_map.get_tag_values_encoders(block_content_id)
    {
        Block::encode(
            encoders,
            ContentType::ExternalData,
            block_content_id,
            encoder,
            src,
        )
    } else {
        Block::encode(
            encoders,
            ContentType::ExternalData,
            block_content_id,
            block_content_encoder_map.default_encoder(),
            src,
        )
    }
}

fn calculate_reference_sequence_md5(
    reference_sequence_repository: &fasta::Repository,
    header: &sam::Header,
    reference_sequence_context: ReferenceSequenceContext,
) -> io::Result<Option<[u8; 16]>> {
    let ReferenceSequenceContext::Some(context) = reference_sequence_context else {
        return Ok(None);
    };

    let reference_sequence_name = header
        .reference_sequences()
        .get_index(context.reference_sequence_id())
        .map(|(name, _)| name)
        .expect("invalid reference sequence ID");

    let interval = context.alignment_start()..=context.alignment_end();

    let sequence = reference_sequence_repository
        .get_interval(reference_sequence_name, interval)?
        .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "missing reference sequence"))?;

    Ok(Some(calculate_normalized_sequence_digest(
        sequence.as_ref(),
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_set_mates() {
        let mut records = [
            Record {
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(0),
                read_length: 4,
                alignment_start: Position::new(5),
                name: Some(b"r0".into()),
                mate_reference_sequence_id: Some(0),
                mate_alignment_start: Position::new(8),
                template_length: 12,
                ..Default::default()
            },
            Record {
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(0),
                read_length: 4,
                alignment_start: Position::new(8),
                name: Some(b"r0".into()),
                mate_reference_sequence_id: Some(0),
                mate_alignment_start: Position::new(13),
                template_length: -12,
                ..Default::default()
            },
            Record {
                name: Some(b"r1".into()),
                ..Default::default()
            },
            Record {
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(0),
                read_length: 4,
                alignment_start: Position::new(13),
                name: Some(b"r0".into()),
                mate_reference_sequence_id: Some(0),
                mate_alignment_start: Position::new(5),
                template_length: -12,
                ..Default::default()
            },
            // template length calculation mismatch
            Record {
                bam_flags: sam::alignment::record::Flags::SEGMENTED
                    | sam::alignment::record::Flags::MATE_REVERSE_COMPLEMENTED,
                reference_sequence_id: Some(0),
                read_length: 4,
                alignment_start: Position::new(100),
                name: Some(b"r2".into()),
                mate_reference_sequence_id: Some(0),
                mate_alignment_start: Position::new(200),
                template_length: 0,
                ..Default::default()
            },
            Record {
                bam_flags: sam::alignment::record::Flags::SEGMENTED
                    | sam::alignment::record::Flags::REVERSE_COMPLEMENTED,
                reference_sequence_id: Some(0),
                read_length: 4,
                alignment_start: Position::new(200),
                name: Some(b"r2".into()),
                mate_reference_sequence_id: Some(0),
                mate_alignment_start: Position::new(100),
                template_length: 0,
                ..Default::default()
            },
        ];

        set_mates(&mut records);

        assert_eq!(records[0].cram_flags, Flags::MATE_IS_DOWNSTREAM);
        assert_eq!(records[0].mate_distance, Some(0));

        assert_eq!(records[1].cram_flags, Flags::MATE_IS_DOWNSTREAM);
        assert_eq!(records[1].mate_distance, Some(1));

        assert_eq!(records[2].cram_flags, Flags::IS_DETACHED);
        assert!(records[2].mate_distance.is_none());

        assert!(records[3].cram_flags.is_empty());
        assert!(records[3].mate_distance.is_none());

        assert_eq!(records[4].cram_flags, Flags::IS_DETACHED);
        assert!(records[4].mate_distance.is_none());

        assert_eq!(records[5].cram_flags, Flags::IS_DETACHED);
        assert!(records[5].mate_distance.is_none());
    }
}
