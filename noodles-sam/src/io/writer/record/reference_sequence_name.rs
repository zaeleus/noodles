use std::io::{self, Write};

use super::MISSING;
use crate::header::ReferenceSequences;

pub(super) fn write_reference_sequence_name<W>(
    writer: &mut W,
    reference_sequences: &ReferenceSequences,
    reference_sequence_id: Option<usize>,
) -> io::Result<()>
where
    W: Write,
{
    let buf = if let Some(id) = reference_sequence_id {
        get_reference_sequence_name(reference_sequences, id)?
    } else {
        &[MISSING]
    };

    writer.write_all(buf)
}

pub(super) fn write_mate_reference_sequence_name<W>(
    writer: &mut W,
    reference_sequences: &ReferenceSequences,
    reference_sequence_id: Option<usize>,
    mate_reference_sequence_id: Option<usize>,
) -> io::Result<()>
where
    W: Write,
{
    const EQ: u8 = b'=';

    match (reference_sequence_id, mate_reference_sequence_id) {
        (Some(id), Some(mate_id)) if id == mate_id => writer.write_all(&[EQ]),
        _ => write_reference_sequence_name(writer, reference_sequences, mate_reference_sequence_id),
    }
}

fn get_reference_sequence_name(
    reference_sequences: &ReferenceSequences,
    reference_sequence_id: usize,
) -> io::Result<&[u8]> {
    reference_sequences
        .get_index(reference_sequence_id)
        .map(|(name, _)| name.as_ref())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid reference sequence ID"))
}

#[cfg(test)]
mod tests {
    use std::num::NonZero;

    use super::*;
    use crate::header::record::value::{Map, map::ReferenceSequence};

    fn build_reference_sequences() -> ReferenceSequences {
        [
            (
                "sq0".into(),
                Map::<ReferenceSequence>::new(const { NonZero::new(8).unwrap() }),
            ),
            (
                "sq1".into(),
                Map::<ReferenceSequence>::new(const { NonZero::new(13).unwrap() }),
            ),
        ]
        .into_iter()
        .collect()
    }

    #[test]
    fn test_write_reference_sequence_name() -> io::Result<()> {
        let mut buf = Vec::new();

        let reference_sequences = build_reference_sequences();

        buf.clear();
        write_reference_sequence_name(&mut buf, &reference_sequences, None)?;
        assert_eq!(buf, b"*");

        buf.clear();
        write_reference_sequence_name(&mut buf, &reference_sequences, Some(0))?;
        assert_eq!(buf, b"sq0");

        buf.clear();
        assert!(matches!(
            write_reference_sequence_name(&mut buf, &reference_sequences, Some(2)),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_write_mate_reference_sequence_name() -> io::Result<()> {
        let mut buf = Vec::new();

        let reference_sequences = build_reference_sequences();

        buf.clear();
        write_mate_reference_sequence_name(&mut buf, &reference_sequences, None, None)?;
        assert_eq!(buf, b"*");

        buf.clear();
        write_mate_reference_sequence_name(&mut buf, &reference_sequences, Some(0), None)?;
        assert_eq!(buf, b"*");

        buf.clear();
        write_mate_reference_sequence_name(&mut buf, &reference_sequences, None, Some(0))?;
        assert_eq!(buf, b"sq0");

        buf.clear();
        write_mate_reference_sequence_name(&mut buf, &reference_sequences, Some(0), Some(0))?;
        assert_eq!(buf, b"=");

        buf.clear();
        write_mate_reference_sequence_name(&mut buf, &reference_sequences, Some(0), Some(1))?;
        assert_eq!(buf, b"sq1");

        Ok(())
    }
}
