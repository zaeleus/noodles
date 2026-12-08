mod header;
pub mod reader;
mod records;

use std::{borrow::Cow, io, iter, sync::Arc};

use noodles_core::Position;
use noodles_fasta as fasta;
use noodles_sam as sam;

pub use self::records::Records;
use self::{
    header::read_header,
    reader::{ExternalDataReaders, Reader},
    records::{Record, record::Name},
};
use super::{
    block::{Block, read_block},
    read_block_as,
};
use crate::{
    calculate_normalized_sequence_digest,
    container::{
        CompressionHeader, ReferenceSequenceContext,
        block::{self, ContentType},
        slice::Header,
    },
    io::BitReader,
};

/// A container slice.
///
/// A slice contains a header, a core data block, and one or more external blocks. This is where
/// the CRAM records are stored.
pub struct Slice<'c> {
    header: Header,
    src: &'c [u8],
}

impl<'c> Slice<'c> {
    pub(crate) fn header(&self) -> &Header {
        &self.header
    }

    /// Returns an iterator over the raw blocks in this slice.
    ///
    /// This is the core data block followed by the external data blocks, as they appear in the
    /// stream. Each block carries its compression method, content type, content ID, uncompressed
    /// size, and compressed source, and can be decoded using [`Block::decode`].
    ///
    /// Unlike [`Self::decode_blocks`], this does not decode anything and does not require the
    /// content types to be what the specification expects, which is what makes it usable to
    /// inspect or validate a container.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram::{self as cram, io::reader::Container};
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// reader.read_header()?;
    ///
    /// let mut container = Container::default();
    ///
    /// while reader.read_container(&mut container)? != 0 {
    ///     for result in container.slices() {
    ///         let slice = result?;
    ///
    ///         for result in slice.blocks() {
    ///             let block = result?;
    ///             println!("{:?} {}", block.content_type, block.uncompressed_size);
    ///         }
    ///     }
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn blocks(&self) -> impl Iterator<Item = io::Result<Block<'c>>> + use<'c, '_> {
        let block_count = self.header.block_count();
        let mut src = self.src;
        let mut i = 0;

        iter::from_fn(move || {
            if i < block_count {
                i += 1;
                Some(read_block(&mut src))
            } else {
                None
            }
        })
    }

    #[allow(clippy::type_complexity)]
    pub fn decode_blocks(
        &self,
    ) -> io::Result<(Cow<'c, [u8]>, Vec<(block::ContentId, Cow<'c, [u8]>)>)> {
        let mut src = self.src;

        let block = read_block_as(&mut src, ContentType::CoreData)?;
        let core_data_src = block.decode()?;

        let external_data_block_count = self.header.block_count() - 1;
        let external_data_srcs = (0..external_data_block_count)
            .map(|_| {
                let block = read_block_as(&mut src, ContentType::ExternalData)?;
                block.decode().map(|src| (block.content_id, src))
            })
            .collect::<io::Result<_>>()?;

        Ok((core_data_src, external_data_srcs))
    }

    /// Reads and returns a list of raw records in this slice.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::io;
    /// use noodles_cram::{self as cram, io::reader::Container};
    /// use noodles_fasta as fasta;
    ///
    /// let data = [];
    /// let mut reader = cram::io::Reader::new(&data[..]);
    /// let header = reader.read_header()?;
    ///
    /// let mut container = Container::default();
    ///
    /// while reader.read_container(&mut container)? != 0 {
    ///     let compression_header = container.compression_header()?;
    ///
    ///     for result in container.slices() {
    ///         let slice = result?;
    ///
    ///         let (core_data_src, external_data_srcs) = slice.decode_blocks()?;
    ///
    ///         let records = slice.records(
    ///             fasta::Repository::default(),
    ///             &header,
    ///             &compression_header,
    ///             &core_data_src,
    ///             &external_data_srcs,
    ///         )?;
    ///
    ///         // ...
    ///     }
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn records<'h: 'c, 'ch: 'c>(
        &self,
        reference_sequence_repository: fasta::Repository,
        header: &'h sam::Header,
        compression_header: &'ch CompressionHeader,
        core_data_src: &'c [u8],
        external_data_srcs: &'c [(block::ContentId, Cow<'c, [u8]>)],
    ) -> io::Result<Records<'c>> {
        let core_data_reader = BitReader::new(core_data_src);

        let mut external_data_readers = ExternalDataReaders::new();

        for (block_content_id, src) in external_data_srcs {
            external_data_readers.insert(*block_content_id, src);
        }

        let reference_sequence_context = self.header.reference_sequence_context();
        let initial_id = self.header.record_counter();

        let mut reader = Reader::new(
            compression_header,
            core_data_reader,
            external_data_readers,
            reference_sequence_context,
            initial_id,
        )?;

        let mut reference_sequences = if reference_sequence_context.is_many() {
            ReferenceSequences::Many(Vec::new())
        } else if let Some(sequence) = get_slice_reference_sequence(
            &reference_sequence_repository,
            header,
            compression_header,
            &self.header,
            external_data_srcs,
        )? {
            ReferenceSequences::One(sequence)
        } else {
            ReferenceSequences::None
        };

        let preservation_map = compression_header.preservation_map();
        let substitution_matrix = preservation_map.substitution_matrix();

        let record_count = self.header.record_count();
        let mut records = Vec::with_capacity(record_count);

        let has_tags = preservation_map
            .tag_sets()
            .iter()
            .any(|set| !set.is_empty());

        let mut data = if has_tags {
            Vec::with_capacity(record_count)
        } else {
            Vec::new()
        };

        let mut features = if matches!(reference_sequence_context, ReferenceSequenceContext::None) {
            Vec::new()
        } else {
            Vec::with_capacity(record_count)
        };

        let mut has_mates = false;

        for _ in 0..record_count {
            let mut record = reader.read_record(&mut data, &mut features)?;

            if !record.bam_flags.is_unmapped() && !record.cram_flags.sequence_is_missing() {
                record.reference_sequence_index = match &mut reference_sequences {
                    ReferenceSequences::None => None,
                    ReferenceSequences::One(_) => Some(0),
                    ReferenceSequences::Many(sequences) => {
                        let reference_sequence_id = record
                            .reference_sequence_id
                            .expect("invalid reference sequence ID");

                        let i = get_record_reference_sequence_index(
                            &reference_sequence_repository,
                            header,
                            reference_sequence_id,
                            sequences,
                        )?;

                        Some(i)
                    }
                };
            }

            has_mates |= record.name.is_none() || record.mate_distance.is_some();

            records.push(record);
        }

        if has_mates {
            resolve_mates(&mut records)?;
        }

        Ok(Records {
            records,
            header,
            reference_sequences,
            substitution_matrix,
            data,
            features,
        })
    }
}

pub fn read_slice<'c>(src: &mut &'c [u8]) -> io::Result<Slice<'c>> {
    let header = read_header(src)?;
    Ok(Slice { header, src })
}

fn resolve_mates(records: &mut [Record]) -> io::Result<()> {
    for i in 0..records.len() {
        let record = &mut records[i];

        if record.name.is_none() {
            record.name = Some(Name::from(record.id));
        }

        let Some(mate_index) = next_mate_index(record, i) else {
            continue;
        };

        if records[mate_index].mate_distance.is_none() {
            resolve_mate_pair(records, i, mate_index);
        } else {
            resolve_mate_chain(records, i);
        }
    }

    Ok(())
}

fn next_mate_index(record: &Record<'_>, i: usize) -> Option<usize> {
    record.mate_distance.map(|len| i + len + 1)
}

fn resolve_mate_pair(records: &mut [Record], i: usize, mate_index: usize) {
    let mid = i + 1;
    let (left, right) = records.split_at_mut(mid);

    let record = &mut left[i];
    let mate = &mut right[mate_index - mid];

    record.mate_distance = None;

    set_mate(record, mate);
    set_mate(mate, record);

    if mate.name.is_none() {
        mate.name = record.name.clone();
    }

    if let Some(span) = calculate_template_span([&*record, &*mate]) {
        record.template_length = span.signed(record);
        mate.template_length = span.signed(mate);
    } else {
        record.template_length = 0;
        mate.template_length = 0;
    }
}

fn resolve_mate_chain(records: &mut [Record], i: usize) {
    let mut j = i;

    while let Some(mate_index) = next_mate_index(&records[j], j) {
        let mid = j + 1;
        let (left, right) = records.split_at_mut(mid);

        let record = &mut left[j];
        let mate = &mut right[mate_index - mid];
        set_mate(record, mate);

        if mate.name.is_none() {
            mate.name = record.name.clone();
        }

        j = mate_index;
    }

    let (left, right) = records.split_at_mut(j);
    let record = &mut right[0];
    let mate = &mut left[i];
    set_mate(record, mate);

    // "The TLEN field is positive for the leftmost segment of the template, negative for the
    // rightmost, and the sign for any middle segment is undefined. If segments cover the same
    // coordinates then the choice of which is leftmost and rightmost is arbitrary..."
    let segments =
        iter::successors(Some(i), |&j| next_mate_index(&records[j], j)).map(|j| &records[j]);
    let span = calculate_template_span(segments);

    let mut next_index = Some(i);

    while let Some(j) = next_index {
        records[j].template_length = span.map_or(0, |s| s.signed(&records[j]));
        next_index = records[j].mate_distance.take().map(|len| j + len + 1);
    }
}

fn set_mate(record: &mut Record, mate: &mut Record) {
    set_mate_chunk(
        &mut record.bam_flags,
        &mut record.mate_reference_sequence_id,
        &mut record.mate_alignment_start,
        mate.bam_flags,
        mate.reference_sequence_id,
        mate.alignment_start,
    );
}

fn set_mate_chunk(
    record_bam_flags: &mut sam::alignment::record::Flags,
    record_mate_reference_sequence_id: &mut Option<usize>,
    record_mate_alignment_start: &mut Option<Position>,
    mate_bam_flags: sam::alignment::record::Flags,
    mate_reference_sequence_id: Option<usize>,
    mate_alignment_start: Option<Position>,
) {
    if mate_bam_flags.is_reverse_complemented() {
        *record_bam_flags |= sam::alignment::record::Flags::MATE_REVERSE_COMPLEMENTED;
    }

    if mate_bam_flags.is_unmapped() {
        *record_bam_flags |= sam::alignment::record::Flags::MATE_UNMAPPED;
    }

    *record_mate_reference_sequence_id = mate_reference_sequence_id;
    *record_mate_alignment_start = mate_alignment_start;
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
    fn signed(&self, record: &Record<'_>) -> i32 {
        let is_positive = if record.alignment_start == Some(self.min_start) {
            if self.min_start_count == 1 {
                true
            } else if let Some(end) = record.alignment_end() {
                if end < self.max_end {
                    true
                } else if self.max_end_count > 1 {
                    record.bam_flags.is_first_segment()
                } else {
                    false
                }
            } else {
                false
            }
        } else {
            false
        };

        if is_positive { self.len } else { -self.len }
    }
}

// _Sequence Alignment/Map Format Specification_ (2025-08-12) § 1.4.9 "TLEN"
fn calculate_template_span<'r, 'c: 'r, I>(records: I) -> Option<TemplateSpan>
where
    I: IntoIterator<Item = &'r Record<'c>>,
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

#[derive(Clone, Debug)]
enum ReferenceSequences<'c> {
    None,
    One(ReferenceSequence<'c>),
    Many(Vec<(usize, Arc<fasta::record::Sequence>)>),
}

impl ReferenceSequences<'_> {
    fn get(&self, i: usize) -> Option<crate::record::ReferenceSequence<'_>> {
        match self {
            Self::None => None,
            Self::One(sequence) => {
                if i == 0 {
                    Some(sequence.as_slice())
                } else {
                    None
                }
            }
            Self::Many(sequences) => {
                sequences
                    .get(i)
                    .map(|(_, sequence)| crate::record::ReferenceSequence::External {
                        sequence: (**sequence).as_ref(),
                    })
            }
        }
    }
}

#[derive(Clone, Debug)]
enum ReferenceSequence<'c> {
    Embedded {
        reference_start: Position,
        sequence: &'c [u8],
    },
    External {
        sequence: Arc<fasta::record::Sequence>,
    },
}

impl ReferenceSequence<'_> {
    fn as_slice(&self) -> crate::record::ReferenceSequence<'_> {
        match self {
            Self::Embedded {
                reference_start,
                sequence,
            } => crate::record::ReferenceSequence::Embedded {
                reference_start: *reference_start,
                sequence,
            },
            Self::External { sequence } => crate::record::ReferenceSequence::External {
                sequence: (**sequence).as_ref(),
            },
        }
    }
}

fn get_slice_reference_sequence<'c>(
    reference_sequence_repository: &fasta::Repository,
    header: &sam::Header,
    compression_header: &CompressionHeader,
    slice_header: &Header,
    external_data_srcs: &'c [(block::ContentId, Cow<'c, [u8]>)],
) -> io::Result<Option<ReferenceSequence<'c>>> {
    let reference_sequence_context = slice_header.reference_sequence_context();

    let ReferenceSequenceContext::Some(context) = reference_sequence_context else {
        return Ok(None);
    };

    let external_reference_sequence_is_required = compression_header
        .preservation_map()
        .external_reference_sequence_is_required();

    let embedded_reference_bases_block_content_id =
        slice_header.embedded_reference_bases_block_content_id();

    if external_reference_sequence_is_required {
        let reference_sequence_name = header
            .reference_sequences()
            .get_index(context.reference_sequence_id())
            .map(|(name, _)| name)
            .expect("invalid slice reference sequence ID");

        let sequence = reference_sequence_repository
            .get(reference_sequence_name)
            .transpose()?
            .expect("invalid slice reference sequence name");

        // § 8.5 "Slice header block" (2024-09-04): "MD5sums should not be validated if the stored
        // checksum is all-zero."
        if let Some(expected_md5) = slice_header.reference_md5() {
            let interval = context.alignment_start()..=context.alignment_end();
            let subsequence = &sequence[interval];
            validate_sequence(subsequence, expected_md5)?;
        }

        Ok(Some(ReferenceSequence::External { sequence }))
    } else if let Some(block_content_id) = embedded_reference_bases_block_content_id {
        let sequence = external_data_srcs
            .iter()
            .find(|(id, _)| *id == block_content_id)
            .map(|(_, src)| src)
            .expect("invalid block content ID");

        Ok(Some(ReferenceSequence::Embedded {
            reference_start: context.alignment_start(),
            sequence,
        }))
    } else {
        Ok(None)
    }
}

fn get_record_reference_sequence_index(
    reference_sequence_repository: &fasta::Repository,
    header: &sam::Header,
    reference_sequence_id: usize,
    reference_sequences: &mut Vec<(usize, Arc<fasta::record::Sequence>)>,
) -> io::Result<usize> {
    if let Some((id, _)) = reference_sequences.last()
        && *id == reference_sequence_id
    {
        return Ok(reference_sequences.len() - 1);
    }

    if let Some(i) = reference_sequences
        .iter()
        .position(|(id, _)| *id == reference_sequence_id)
    {
        return Ok(i);
    }

    let reference_sequence_name = header
        .reference_sequences()
        .get_index(reference_sequence_id)
        .map(|(name, _)| name)
        .expect("invalid reference sequence ID");

    let sequence = reference_sequence_repository
        .get(reference_sequence_name)
        .transpose()?
        .expect("invalid reference sequence name");

    let i = reference_sequences.len();
    reference_sequences.push((reference_sequence_id, sequence));

    Ok(i)
}

fn validate_sequence(sequence: &[u8], expected_checksum: &[u8; 16]) -> io::Result<()> {
    let actual_checksum = calculate_normalized_sequence_digest(sequence);

    if &actual_checksum == expected_checksum {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "reference sequence checksum mismatch: expected {expected_checksum:?}, got {actual_checksum:?}"
            ),
        ))
    }
}

#[cfg(test)]
mod tests {
    use bstr::ByteSlice;

    use super::*;
    use crate::record::Flags;

    #[test]
    fn test_blocks() -> io::Result<()> {
        use crate::container::{
            ReferenceSequenceContext,
            block::{CompressionMethod, ContentType},
        };

        // An external data block with a content ID of 1 and the data b"ndls".
        const SRC: [u8; 13] = [
            0x00, // compression method = none (0)
            0x04, // content type = external data (4)
            0x01, // block content ID = 1
            0x04, // size in bytes = 4
            0x04, // raw size in bytes = 4
            0x6e, 0x64, 0x6c, 0x73, // data = b"ndls"
            0xd7, 0x12, 0x46, 0x3e, // CRC32 = 3e4612d7
        ];

        let header = Header {
            reference_sequence_context: ReferenceSequenceContext::None,
            record_count: 0,
            record_counter: 0,
            block_count: 1,
            block_content_ids: vec![1],
            embedded_reference_bases_block_content_id: None,
            reference_md5: None,
            optional_tags: Vec::new(),
        };

        let slice = Slice {
            header,
            src: &SRC[..],
        };

        let blocks: Vec<_> = slice.blocks().collect::<io::Result<_>>()?;

        assert_eq!(blocks.len(), 1);

        let block = &blocks[0];
        assert_eq!(block.compression_method, CompressionMethod::None);
        assert_eq!(block.content_type, ContentType::ExternalData);
        assert_eq!(block.content_id, 1);
        assert_eq!(block.uncompressed_size, 4);
        assert_eq!(block.src, b"ndls");
        assert_eq!(*block.decode()?, b"ndls"[..]);

        Ok(())
    }

    #[test]
    fn test_resolve_mates() -> io::Result<()> {
        let mut records = vec![
            Record {
                id: 1,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(5),
                mate_distance: Some(0),
                ..Default::default()
            },
            Record {
                id: 2,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(8),
                mate_distance: Some(1),
                ..Default::default()
            },
            Record {
                id: 3,
                ..Default::default()
            },
            Record {
                id: 4,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(13),
                ..Default::default()
            },
            Record {
                id: 5,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(11),
                mate_distance: Some(0),
                ..Default::default()
            },
            Record {
                id: 6,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(5),
                mate_distance: Some(0),
                ..Default::default()
            },
            Record {
                id: 7,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(13),
                ..Default::default()
            },
        ];

        resolve_mates(&mut records)?;

        let name_1 = b"1".as_bstr();

        assert_eq!(
            records[0].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_1)
        );
        assert_eq!(
            records[0].mate_reference_sequence_id,
            records[1].reference_sequence_id
        );
        assert_eq!(records[0].mate_alignment_start, records[1].alignment_start);
        assert_eq!(records[0].template_length, 12);

        assert_eq!(
            records[1].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_1)
        );
        assert_eq!(
            records[1].mate_reference_sequence_id,
            records[3].reference_sequence_id
        );
        assert_eq!(records[1].mate_alignment_start, records[3].alignment_start);
        assert_eq!(records[1].template_length, -12);

        let name_3 = b"3".as_bstr();
        assert_eq!(
            records[2].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_3)
        );

        assert_eq!(
            records[3].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_1)
        );
        assert_eq!(
            records[3].mate_reference_sequence_id,
            records[0].reference_sequence_id
        );
        assert_eq!(records[3].mate_alignment_start, records[0].alignment_start);
        assert_eq!(records[3].template_length, -12);

        let name_5 = b"5".as_bstr();

        assert_eq!(
            records[4].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_5)
        );
        assert_eq!(
            records[4].mate_reference_sequence_id,
            records[5].reference_sequence_id
        );
        assert_eq!(records[4].mate_alignment_start, records[5].alignment_start);
        assert_eq!(records[4].template_length, -12);

        assert_eq!(
            records[5].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_5)
        );
        assert_eq!(
            records[5].mate_reference_sequence_id,
            records[6].reference_sequence_id
        );
        assert_eq!(records[5].mate_alignment_start, records[6].alignment_start);
        assert_eq!(records[5].template_length, 12);

        assert_eq!(
            records[6].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(name_5)
        );
        assert_eq!(
            records[6].mate_reference_sequence_id,
            records[4].reference_sequence_id
        );
        assert_eq!(records[6].mate_alignment_start, records[4].alignment_start);
        assert_eq!(records[6].template_length, -12);

        Ok(())
    }

    #[test]
    fn test_calculate_template_span() {
        use sam::alignment::record::Flags;

        // --> -->
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // --> <--
        // This is the example given in _Sequence Alignment/Map Format Specification_ (2025-08-12)
        // § 1.4.9 "TLEN" (footnote 15).
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // <-- -->
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // <-- <--
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // same starts, different ends
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::FIRST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::LAST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 100,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((100, -100))
        );

        // record == mate
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::FIRST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::LAST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((50, -50))
        );

        // placed unmapped mate
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::UNMAPPED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert!(calculate_template_span([&record, &mate]).is_none());

        // reference sequence ID mismatch
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(1),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert!(calculate_template_span([&record, &mate]).is_none());

        // no alignment start position
        let record = Record::default();
        assert!(calculate_template_span([&record, &record]).is_none());

        // no segments
        assert!(calculate_template_span(iter::empty()).is_none());
    }
}
