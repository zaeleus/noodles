use std::{
    io::{self, BufRead},
    sync::LazyLock,
};

use memchr::{memchr, memchr2, memmem};

use crate::{Record, record::fields::Bounds};

const LINE_FEED: u8 = b'\n';
const CARRIAGE_RETURN: u8 = b'\r';

const SEPARATOR: u8 = b'\t';

pub(crate) fn read_record<R>(reader: &mut R, record: &mut Record) -> io::Result<usize>
where
    R: BufRead,
{
    if is_eof(reader)? {
        return Ok(0);
    }

    let fields = record.fields_mut();

    let buf = &mut fields.buf;
    buf.clear();

    match read_record_inner(reader, buf, &mut fields.bounds) {
        Ok(len) => Ok(len),
        Err(e) => {
            fields.reset();
            Err(e)
        }
    }
}

fn read_record_inner<R>(reader: &mut R, dst: &mut Vec<u8>, bounds: &mut Bounds) -> io::Result<usize>
where
    R: BufRead,
{
    let ends = [
        &mut bounds.name_end,
        &mut bounds.flags_end,
        &mut bounds.reference_sequence_name_end,
        &mut bounds.alignment_start_end,
        &mut bounds.mapping_quality_end,
        &mut bounds.cigar_end,
        &mut bounds.mate_reference_sequence_name_end,
        &mut bounds.mate_alignment_start_end,
        &mut bounds.template_length_end,
        &mut bounds.sequence_end,
    ];

    let mut len = 0;

    for end in ends {
        len += read_required_field(reader, dst)?;
        *end = dst.len();
        dst.push(SEPARATOR);
    }

    let (n, terminator) = read_last_required_field(reader, dst)?;
    len += n;
    bounds.quality_scores_end = dst.len();

    if matches!(terminator, Terminator::Separator) {
        dst.push(SEPARATOR);
        len += read_data_fields(reader, dst)?;
    }

    Ok(len)
}

fn is_eof<R>(reader: &mut R) -> io::Result<bool>
where
    R: BufRead,
{
    reader.fill_buf().map(|src| src.is_empty())
}

fn read_required_field<R>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<usize>
where
    R: BufRead,
{
    let prev_end = dst.len();
    let (len, terminator) = read_field(reader, dst)?;

    match terminator {
        Terminator::Separator => {
            if dst[prev_end..].is_empty() {
                Err(io::Error::new(io::ErrorKind::InvalidData, "missing field"))
            } else {
                Ok(len)
            }
        }
        Terminator::Eol => Err(io::Error::new(io::ErrorKind::InvalidData, "unexpected EOL")),
        Terminator::None => Err(io::Error::from(io::ErrorKind::UnexpectedEof)),
    }
}

fn read_last_required_field<R>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<(usize, Terminator)>
where
    R: BufRead,
{
    let prev_end = dst.len();
    let (len, terminator) = read_field(reader, dst)?;

    if len == 0 {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    } else if dst[prev_end..].is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "missing field"));
    }

    Ok((len, terminator))
}

fn read_data_fields<R>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<usize>
where
    R: BufRead,
{
    static FINDER: LazyLock<memmem::Finder<'static>> =
        LazyLock::new(|| memmem::Finder::new(&[SEPARATOR, SEPARATOR]));

    let start = dst.len();

    let (len, is_eol) = read_line(reader, dst)?;

    if len == 0 {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    let fields = &dst[start..];

    if fields.is_empty() || fields[0] == SEPARATOR || FINDER.find(fields).is_some() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "missing field"));
    }

    if fields[fields.len() - 1] == SEPARATOR {
        let kind = if is_eol {
            io::ErrorKind::InvalidData
        } else {
            io::ErrorKind::UnexpectedEof
        };

        return Err(io::Error::new(kind, "missing field"));
    }

    Ok(len)
}

fn read_line<R>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<(usize, bool)>
where
    R: BufRead,
{
    let start = dst.len();
    let mut len = 0;
    let mut is_eol = false;

    loop {
        let src = reader.fill_buf()?;

        if src.is_empty() {
            break;
        }

        let (buf, n) = match memchr(LINE_FEED, src) {
            Some(i) => {
                is_eol = true;
                (&src[..i], i + 1)
            }
            None => (src, src.len()),
        };

        dst.extend(buf);
        len += n;
        reader.consume(n);

        if is_eol {
            break;
        }
    }

    if is_eol && dst[start..].ends_with(&[CARRIAGE_RETURN]) {
        dst.pop();
    }

    Ok((len, is_eol))
}

#[derive(Clone, Copy)]
enum Terminator {
    Separator,
    Eol,
    None,
}

impl Terminator {
    fn is_eol(self) -> bool {
        matches!(self, Terminator::Eol)
    }
}

fn read_field<R>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<(usize, Terminator)>
where
    R: BufRead,
{
    let prev_end = dst.len();

    let mut terminator = Terminator::None;
    let mut len = 0;

    while matches!(terminator, Terminator::None) {
        let src = reader.fill_buf()?;

        if src.is_empty() {
            break;
        }

        let (buf, n) = match memchr2(SEPARATOR, LINE_FEED, src) {
            Some(i) => {
                terminator = match src[i] {
                    SEPARATOR => Terminator::Separator,
                    LINE_FEED => Terminator::Eol,
                    _ => unreachable!(),
                };

                (&src[..i], i + 1)
            }
            None => (src, src.len()),
        };

        dst.extend(buf);
        len += n;
        reader.consume(n);
    }

    let field = &dst[prev_end..];

    if terminator.is_eol() && field.ends_with(&[CARRIAGE_RETURN]) {
        dst.pop();
    }

    Ok((len, terminator))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::fields::Bounds;

    #[test]
    fn test_read_record() -> io::Result<()> {
        let mut record = Record::default();

        assert_eq!(read_record(&mut io::empty(), &mut record)?, 0);

        read_record(
            &mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\n"[..],
            &mut record,
        )?;
        assert_eq!(record, Record::default());

        read_record(
            &mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\r\n"[..],
            &mut record,
        )?;
        assert_eq!(record, Record::default());

        read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*"[..], &mut record)?;
        assert_eq!(record, Record::default());

        read_record(
            &mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\n"[..],
            &mut record,
        )?;
        assert_eq!(
            record.fields().buf,
            b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0"
        );
        assert_eq!(record.fields().bounds, Bounds::default());

        read_record(
            &mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\tCO:Z:ndls\n"[..],
            &mut record,
        )?;
        assert_eq!(
            record.fields().buf,
            b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\tCO:Z:ndls"
        );
        assert_eq!(record.fields().bounds, Bounds::default());

        read_record(
            &mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\tCO:Z:ndls\r\n"[..],
            &mut record,
        )?;
        assert_eq!(
            record.fields().buf,
            b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\tCO:Z:ndls"
        );
        assert_eq!(record.fields().bounds, Bounds::default());

        assert!(matches!(
            read_record(&mut &b"\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\t\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\t\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\t\tCO:Z:ndls\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\t\tCO:Z:ndls\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        Ok(())
    }

    #[test]
    fn test_read_last_required_field() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        read_last_required_field(&mut &b"*"[..], &mut buf)?;
        assert_eq!(buf, b"*");

        buf.clear();
        assert!(matches!(
            read_last_required_field(&mut io::empty(), &mut buf),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        buf.clear();
        assert!(matches!(
            read_last_required_field(&mut &b"\t"[..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        buf.clear();
        assert!(matches!(
            read_last_required_field(&mut &b"\n"[..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        buf.clear();
        buf.extend(b"\r");
        assert!(matches!(
            read_last_required_field(&mut &b"\n"[..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
