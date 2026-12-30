use std::{
    io::{self, BufRead},
    sync::LazyLock,
};

use memchr::{memchr, memchr_iter, memmem};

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
    let (len, is_eol) = read_line(reader, dst)?;
    parse_bounds(dst, is_eol, bounds)?;
    Ok(len)
}

fn parse_bounds(src: &[u8], is_eol: bool, bounds: &mut Bounds) -> io::Result<()> {
    let mut iter = memchr_iter(SEPARATOR, src);
    let mut start = 0;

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

    for end in ends {
        let Some(i) = iter.next() else {
            if is_eol {
                return Err(io::Error::new(io::ErrorKind::InvalidData, "unexpected EOL"));
            } else {
                return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
            }
        };

        if i == start {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "missing field"));
        }

        *end = i;
        start = i + 1;
    }

    match iter.next() {
        Some(i) => {
            if i == start {
                return Err(io::Error::new(io::ErrorKind::InvalidData, "missing field"));
            }

            bounds.quality_scores_end = i;
            validate_data_fields(&src[i + 1..], is_eol)?;
        }
        None => {
            if start == src.len() {
                let kind = if is_eol {
                    io::ErrorKind::InvalidData
                } else {
                    io::ErrorKind::UnexpectedEof
                };

                return Err(io::Error::new(kind, "missing field"));
            }

            bounds.quality_scores_end = src.len();
        }
    }

    Ok(())
}

fn validate_data_fields(fields: &[u8], is_eol: bool) -> io::Result<()> {
    static FINDER: LazyLock<memmem::Finder<'static>> =
        LazyLock::new(|| memmem::Finder::new(&[SEPARATOR, SEPARATOR]));

    if fields.is_empty() {
        let kind = if is_eol {
            io::ErrorKind::InvalidData
        } else {
            io::ErrorKind::UnexpectedEof
        };

        return Err(io::Error::new(kind, "missing field"));
    }

    if fields[0] == SEPARATOR || FINDER.find(fields).is_some() {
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

    Ok(())
}

fn is_eof<R>(reader: &mut R) -> io::Result<bool>
where
    R: BufRead,
{
    reader.fill_buf().map(|src| src.is_empty())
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
}
