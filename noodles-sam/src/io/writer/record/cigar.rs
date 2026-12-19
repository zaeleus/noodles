mod op;

use std::io::{self, Write};

use self::op::{MAX_ENCODED_SIZE, encode_op};
use super::MISSING;
use crate::alignment::record::{
    Cigar,
    cigar::{Encoding, decode_op},
};

const BUF_SIZE: usize = 256;

/// Writes a SAM record CIGAR string.
///
/// # Examples
///
/// ```
/// use noodles_sam::{
///     alignment::{
///         record::cigar::{op::Kind, Op},
///         record_buf::Cigar,
///     },
///     io::writer::record::write_cigar,
/// };
///
/// let mut buf = Vec::new();
/// let cigar = Cigar::default();
/// write_cigar(&mut buf, &cigar)?;
/// assert_eq!(buf, b"*");
///
/// let mut buf = Vec::new();
/// let cigar: Cigar = [Op::new(Kind::Match, 4)].into_iter().collect();
/// write_cigar(&mut buf, &cigar)?;
/// assert_eq!(buf, b"4M");
/// # Ok::<_, std::io::Error>(())
/// ```
pub fn write_cigar<W, C>(writer: &mut W, cigar: &C) -> io::Result<()>
where
    W: Write,
    C: Cigar,
{
    write_cigar_inner(writer, cigar)?;
    Ok(())
}

pub(super) fn write_cigar_inner<W, C>(writer: &mut W, cigar: &C) -> io::Result<usize>
where
    W: Write,
    C: Cigar,
{
    match cigar.encoding() {
        Some(Encoding::FourBytePacked(src)) => write_four_byte_packed_cigar(writer, src),
        None => write_generic_cigar(writer, cigar),
    }
}

fn write_four_byte_packed_cigar<W>(writer: &mut W, src: &[u8]) -> io::Result<usize>
where
    W: Write,
{
    if src.is_empty() {
        writer.write_all(&[MISSING])?;
        return Ok(0);
    }

    let (chunks, []) = src.as_chunks() else {
        unreachable!();
    };

    let mut buf = [0; BUF_SIZE];
    let mut pos = 0;
    let mut read_length = 0;

    for chunk in chunks {
        let n = u32::from_le_bytes(*chunk);
        let op = decode_op(n)?;

        if op.kind().consumes_read() {
            read_length += op.len();
        }

        if pos + MAX_ENCODED_SIZE > BUF_SIZE {
            writer.write_all(&buf[..pos])?;
            pos = 0;
        }

        pos += encode_op(&mut buf[pos..], op);
    }

    if pos > 0 {
        writer.write_all(&buf[..pos])?;
    }

    Ok(read_length)
}

fn write_generic_cigar<W, C>(writer: &mut W, cigar: &C) -> io::Result<usize>
where
    W: Write,
    C: Cigar,
{
    if cigar.is_empty() {
        writer.write_all(&[MISSING])?;
        return Ok(0);
    }

    let mut buf = [0; BUF_SIZE];
    let mut pos = 0;
    let mut read_length = 0;

    for result in cigar.iter() {
        let op = result?;

        if op.kind().consumes_read() {
            read_length += op.len();
        }

        if pos + MAX_ENCODED_SIZE > BUF_SIZE {
            writer.write_all(&buf[..pos])?;
            pos = 0;
        }

        pos += encode_op(&mut buf[pos..], op);
    }

    if pos > 0 {
        writer.write_all(&buf[..pos])?;
    }

    Ok(read_length)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment::{
        record::cigar::{Op, op::Kind},
        record_buf::Cigar as CigarBuf,
    };

    #[test]
    fn test_write_cigar() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, cigar: &CigarBuf, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_cigar(buf, cigar)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let cigar = CigarBuf::default();
        t(&mut buf, &cigar, b"*")?;

        let cigar = [Op::new(Kind::Match, 4)].into_iter().collect();
        t(&mut buf, &cigar, b"4M")?;

        let cigar: CigarBuf = [Op::new(Kind::Match, 4), Op::new(Kind::HardClip, 2)]
            .into_iter()
            .collect();
        t(&mut buf, &cigar, b"4M2H")?;

        Ok(())
    }

    #[test]
    fn test_write_four_byte_packed_cigar() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        let actual_read_length = write_four_byte_packed_cigar(&mut buf, &[])?;
        assert_eq!(buf, b"*");
        assert_eq!(actual_read_length, 0);

        buf.clear();
        let src = [0x40, 0x00, 0x00, 0x00];
        let actual_read_length = write_four_byte_packed_cigar(&mut buf, &src)?;
        assert_eq!(buf, b"4M");
        assert_eq!(actual_read_length, 4);

        buf.clear();
        let src = [0x40, 0x00, 0x00, 0x00, 0x25, 0x00, 0x00, 0x00];
        let actual_read_length = write_four_byte_packed_cigar(&mut buf, &src)?;
        assert_eq!(buf, b"4M2H");
        assert_eq!(actual_read_length, 4);

        buf.clear();
        let src = [0x0f, 0x00, 0x00, 0x00];
        assert!(matches!(
            write_four_byte_packed_cigar(&mut buf, &src),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
