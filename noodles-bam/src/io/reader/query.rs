mod records;

use std::io;

use noodles_bgzf as bgzf;
use noodles_core::region::Interval;
use noodles_csi::{self as csi, binning_index::index::reference_sequence::bin::Chunk};
use noodles_sam::alignment::Record as _;

pub use self::records::Records;

use crate::Record;

/// A reader over records of a BAM reader that intersects a given region.
///
/// This is created by calling [`super::Reader::query`].
pub struct Query<'r, R> {
    inner: super::Reader<csi::io::Query<'r, R>>,
    reference_sequence_id: usize,
    interval: Interval,
}

impl<'r, R> Query<'r, R>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    pub(super) fn new(
        reader: &'r mut R,
        chunks: Vec<Chunk>,
        reference_sequence_id: usize,
        interval: Interval,
    ) -> Self {
        Self {
            inner: super::Reader::from(csi::io::Query::new(reader, chunks)),
            reference_sequence_id,
            interval,
        }
    }

    /// Reads a record.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::fs::File;
    /// use noodles_bam::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut query = reader.query(&header, &index, &region)?;
    ///
    /// let mut record = bam::Record::default();
    ///
    /// while query.read_record(&mut record)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<usize> {
        next_record(
            &mut self.inner,
            record,
            self.reference_sequence_id,
            self.interval,
        )
    }

    /// Returns an iterator over records.
    ///
    /// ```no_run
    /// # use std::fs::File;
    /// use noodles_bam::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let query = reader.query(&header, &index, &region)?;
    ///
    /// let mut record = bam::Record::default();
    ///
    /// for result in query.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn records(self) -> Records<'r, R> {
        Records::new(self)
    }
}

pub(crate) fn intersects(
    record: &Record,
    reference_sequence_id: usize,
    region_interval: Interval,
) -> io::Result<bool> {
    let Some(id) = record.reference_sequence_id().transpose()? else {
        return Ok(false);
    };

    if id != reference_sequence_id {
        return Ok(false);
    }

    if interval_is_unbounded(region_interval) {
        Ok(true)
    } else {
        match (
            record.alignment_start().transpose()?,
            record.alignment_end().transpose()?,
        ) {
            (Some(start), Some(end)) => {
                let alignment_interval = (start..=end).into();
                Ok(region_interval.intersects(alignment_interval))
            }
            _ => Ok(false),
        }
    }
}

fn interval_is_unbounded(interval: Interval) -> bool {
    interval.start().is_none() && interval.end().is_none()
}

fn next_record<R>(
    reader: &mut super::Reader<csi::io::Query<'_, R>>,
    record: &mut Record,
    reference_sequence_id: usize,
    interval: Interval,
) -> io::Result<usize>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    loop {
        match reader.read_record(record)? {
            0 => return Ok(0),
            n => {
                if is_past(record, reference_sequence_id, interval)? {
                    reader.get_mut().skip_past_interval();
                } else if intersects(record, reference_sequence_id, interval)? {
                    return Ok(n);
                }
            }
        }
    }
}

/// Returns whether a record starts past the end of the query interval, i.e., it is on a later
/// reference sequence, unplaced, or on the same one but starting after the interval end.
pub(crate) fn is_past(
    record: &Record,
    reference_sequence_id: usize,
    interval: Interval,
) -> io::Result<bool> {
    let Some(id) = record.reference_sequence_id().transpose()? else {
        return Ok(true);
    };

    if id != reference_sequence_id {
        return Ok(id > reference_sequence_id);
    }

    match (record.alignment_start().transpose()?, interval.end()) {
        (Some(start), Some(end)) => Ok(start > end),
        _ => Ok(false),
    }
}

#[cfg(test)]
mod tests {
    use std::{io::Cursor, num::NonZero};

    use noodles_core::Position;
    use noodles_csi::binning_index::Indexer;
    use noodles_sam::{
        self as sam,
        alignment::{
            RecordBuf,
            io::Write,
            record::{
                Flags,
                cigar::{Op, op::Kind},
            },
        },
        header::record::value::{Map, map::ReferenceSequence},
    };

    use super::*;
    use crate::{bai, io::Writer};

    fn write(header: &sam::Header, records: &[RecordBuf]) -> io::Result<Vec<u8>> {
        let mut writer = Writer::new(Vec::new());
        writer.write_header(header)?;

        for record in records {
            writer.write_alignment_record(header, record)?;
        }

        writer.into_inner().finish()
    }

    fn index(src: &[u8]) -> io::Result<bai::Index> {
        let mut reader = crate::io::Reader::new(src);
        let header = reader.read_header()?;

        let mut indexer = Indexer::default();
        let mut chunk_start = reader.get_ref().virtual_position();

        let mut record = Record::default();

        while reader.read_record(&mut record)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();

            let alignment_context = match (
                record.reference_sequence_id().transpose()?,
                record.alignment_start().transpose()?,
                record.alignment_end().transpose()?,
            ) {
                (Some(id), Some(start), Some(end)) => {
                    let is_mapped = !record.flags().is_unmapped();
                    Some((id, start, end, is_mapped))
                }
                _ => None,
            };

            let chunk = Chunk::new(chunk_start, chunk_end);

            indexer
                .add_record(alignment_context, chunk)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

            chunk_start = chunk_end;
        }

        Ok(indexer.build(header.reference_sequences().len()))
    }

    #[test]
    fn test_next() -> Result<(), Box<dyn std::error::Error>> {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "sq0",
                Map::<ReferenceSequence>::new(const { NonZero::new(8).unwrap() }),
            )
            .add_reference_sequence(
                "sq1",
                Map::<ReferenceSequence>::new(const { NonZero::new(13).unwrap() }),
            )
            .build();

        let records = [
            RecordBuf::builder()
                .set_reference_sequence_id(0)
                .set_flags(Flags::default())
                .set_alignment_start(Position::MIN)
                .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                .build(),
            RecordBuf::builder()
                .set_reference_sequence_id(1)
                .set_flags(Flags::default())
                .set_alignment_start(Position::MIN)
                .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                .build(),
            RecordBuf::builder()
                .set_reference_sequence_id(1)
                .set_flags(Flags::default())
                .set_alignment_start(Position::try_from(8)?)
                .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                .build(),
        ];

        let src = write(&header, &records)?;
        let index = index(&src)?;

        let mut reader = crate::io::Reader::new(Cursor::new(src));

        let region = "sq1:2-5".parse()?;
        let query = reader.query(&header, &index, &region)?;

        let actual: Vec<_> = query
            .records()
            .map(|result| {
                result.and_then(|record| RecordBuf::try_from_alignment_record(&header, &record))
            })
            .collect::<Result<_, _>>()?;

        let expected = [records[1].clone()];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_read_record_matches_a_filtered_scan() -> Result<(), Box<dyn std::error::Error>> {
        const LEN: usize = 1 << 16;

        let header = sam::Header::builder()
            .add_reference_sequence(
                "sq0",
                Map::<ReferenceSequence>::new(const { NonZero::new(LEN).unwrap() }),
            )
            .add_reference_sequence(
                "sq1",
                Map::<ReferenceSequence>::new(const { NonZero::new(LEN).unwrap() }),
            )
            .build();

        // Sorted records with spans from 1 to 4,000 bases, so some start well before the regions
        // they intersect, then placed unmapped records and unplaced records at the end.
        let mut records = Vec::new();
        let mut state: u32 = 1;

        for reference_sequence_id in 0..2 {
            let mut start = 1;

            while start < LEN - 4096 {
                state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                let span = 1 + (state >> 16) as usize % 4000;

                let builder = RecordBuf::builder()
                    .set_reference_sequence_id(reference_sequence_id)
                    .set_alignment_start(Position::try_from(start)?);

                let record = if state % 31 == 0 {
                    builder.set_flags(Flags::UNMAPPED).build()
                } else {
                    builder
                        .set_flags(Flags::default())
                        .set_cigar([Op::new(Kind::Match, span)].into_iter().collect())
                        .build()
                };

                records.push(record);
                start += (state >> 20) as usize % 64;
            }
        }

        for _ in 0..8 {
            records.push(RecordBuf::builder().set_flags(Flags::UNMAPPED).build());
        }

        let src = write(&header, &records)?;
        let index = index(&src)?;

        let mut reader = crate::io::Reader::new(Cursor::new(src.clone()));
        reader.read_header()?;
        let all: Vec<_> = reader.records().collect::<Result<_, _>>()?;

        let mut reader = crate::io::Reader::new(Cursor::new(src));

        for raw_region in [
            "sq0",
            "sq0:1-1",
            "sq0:1-1000",
            "sq0:20000-20000",
            "sq0:30000-50000",
            "sq0:60000-65536",
            "sq1",
            "sq1:1-16384",
            "sq1:16384-16385",
            "sq1:40000-40999",
        ] {
            let region = raw_region.parse()?;
            let reference_sequence_id =
                crate::io::reader::resolve_region(header.reference_sequences(), &region)?;

            let mut query = reader.query(&header, &index, &region)?;
            let mut record = Record::default();
            let mut actual = Vec::new();

            while query.read_record(&mut record)? != 0 {
                actual.push(record.clone());
            }

            let mut expected = Vec::new();

            for record in &all {
                if intersects(record, reference_sequence_id, region.interval())? {
                    expected.push(record.clone());
                }
            }

            assert!(!expected.is_empty(), "{raw_region}");
            assert_eq!(actual, expected, "{raw_region}");
        }

        Ok(())
    }
}
