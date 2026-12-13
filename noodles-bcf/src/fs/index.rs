use std::{io, path::Path};

use noodles_bgzf as bgzf;
use noodles_core::Position;
use noodles_csi::{self as csi, binning_index::index::reference_sequence::bin::Chunk};
use noodles_vcf::{header::Contigs, variant::Record as _};

use crate::{Record, io::Reader};

#[cfg(target_pointer_width = "16")]
const MAX_BCF_POSITION: Position = Position::new(u16::MAX as usize).unwrap();

#[cfg(not(target_pointer_width = "16"))]
const MAX_BCF_POSITION: Position = Position::new(1 << 31).unwrap();

/// Indexes a BCF file.
///
/// The input must be coordinate-sorted.
///
/// See also [`csi::fs::write`] to write the resulting [`csi::Index`].
///
/// # Examples
///
/// ```no_run
/// use noodles_bcf as bcf;
/// let _index = bcf::fs::index("sample.bcf")?;
/// Ok::<_, std::io::Error>(())
/// ```
pub fn index<P>(src: P) -> io::Result<csi::Index>
where
    P: AsRef<Path>,
{
    let mut reader = super::open(src)?;
    index_inner(&mut reader)
}

fn index_inner<R>(reader: &mut Reader<R>) -> io::Result<csi::Index>
where
    R: bgzf::io::Read,
{
    let header = reader.read_header()?;

    let max_position = estimate_max_position(header.contigs())?;

    let mut indexer = crate::index::indexer::Builder::default()
        .set_max_position_hint(max_position)
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    let mut record = Record::default();
    let mut start_position = reader.get_ref().virtual_position();

    while reader.read_record(&mut record)? != 0 {
        let end_position = reader.get_ref().virtual_position();
        let chunk = Chunk::new(start_position, end_position);

        let reference_sequence_id = record.reference_sequence_id()?;

        let start = record
            .variant_start()
            .transpose()?
            .expect("missing variant start");

        let end = record.variant_end(&header)?;

        indexer
            .add_record(Some((reference_sequence_id, start, end, true)), chunk)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        start_position = end_position;
    }

    Ok(indexer.build(header.contigs().len()))
}

fn estimate_max_position(contigs: &Contigs) -> io::Result<Position> {
    let mut has_missing_length = false;
    let mut max_len = 0;

    for contig in contigs.values() {
        if let Some(len) = contig.length() {
            if len == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid reference sequence length",
                ));
            } else {
                max_len = max_len.max(len);
            }
        } else {
            has_missing_length = true;
        }
    }

    if has_missing_length {
        return Ok(MAX_BCF_POSITION);
    }

    Ok(Position::new(max_len).unwrap_or(MAX_BCF_POSITION))
}

#[cfg(test)]
mod tests {
    use noodles_core::Position;
    use noodles_csi::{BinningIndex, binning_index::ReferenceSequence as _};
    use noodles_vcf::{
        self as vcf,
        header::record::value::{Map, map::Contig},
        variant::{RecordBuf, io::Write},
    };

    use super::*;

    #[test]
    fn test_index() -> Result<(), Box<dyn std::error::Error>> {
        let mut writer = crate::io::Writer::new(Vec::new());

        let header = vcf::Header::builder()
            .add_contig("sq0", Map::<Contig>::builder().set_length(1).build()?)
            .build();

        writer.write_header(&header)?;

        let record = RecordBuf::builder()
            .set_reference_sequence_name("sq0")
            .set_variant_start(Position::MIN)
            .set_reference_bases("N")
            .build();

        writer.write_variant_record(&header, &record)?;
        writer.try_finish()?;

        let src = writer.into_inner().into_inner();
        let mut reader = Reader::new(&src[..]);

        let index = index_inner(&mut reader)?;

        assert_eq!(index.min_shift(), 14);
        assert_eq!(index.depth(), 5);
        assert!(index.header().is_none());

        let reference_sequences = index.reference_sequences();
        assert_eq!(reference_sequences.len(), 1);

        let sq0 = &reference_sequences[0];
        let bins = sq0.bins();
        assert_eq!(bins.len(), 1);
        assert!(bins.contains_key(&4681));

        assert_eq!(
            sq0.metadata().map(|metadata| (
                metadata.mapped_record_count(),
                metadata.unmapped_record_count()
            )),
            Some((1, 0))
        );

        assert_eq!(index.unplaced_unmapped_record_count(), Some(0));

        Ok(())
    }

    #[test]
    fn test_estimate_max_position() -> Result<(), Box<dyn std::error::Error>> {
        let contigs = Contigs::new();
        assert_eq!(estimate_max_position(&contigs)?, MAX_BCF_POSITION);

        let contigs = [
            (
                String::from("sq0"),
                Map::<Contig>::builder().set_length(8).build()?,
            ),
            (
                String::from("sq1"),
                Map::<Contig>::builder().set_length(13).build()?,
            ),
        ]
        .into_iter()
        .collect();
        assert_eq!(
            estimate_max_position(&contigs)?,
            const { Position::new(13).unwrap() }
        );

        let contigs = [
            (
                String::from("sq0"),
                Map::<Contig>::builder().set_length(8).build()?,
            ),
            (String::from("sq1"), Map::<Contig>::default()),
        ]
        .into_iter()
        .collect();
        assert_eq!(estimate_max_position(&contigs)?, MAX_BCF_POSITION);

        let contigs = [(
            String::from("sq0"),
            Map::<Contig>::builder().set_length(0).build()?,
        )]
        .into_iter()
        .collect();
        assert!(matches!(
            estimate_max_position(&contigs),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
