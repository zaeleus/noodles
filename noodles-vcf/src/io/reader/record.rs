use std::{
    io::{self, BufRead},
    mem,
    sync::LazyLock,
};

use memchr::{memchr, memchr_iter, memmem};

use crate::{
    Record,
    record::fields::{Bounds, Fields},
};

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

    let mut buf = mem::take(&mut fields.buf).into_bytes();
    buf.clear();

    let len = match read_record_inner(reader, &mut buf, &mut fields.bounds) {
        Ok(n) => n,
        Err(e) => {
            fields_reset_with_buf(fields, buf);
            return Err(e);
        }
    };

    match String::from_utf8(buf) {
        Ok(buf) => {
            fields.buf = buf;
            Ok(len)
        }
        Err(e) => {
            let err = io::Error::new(io::ErrorKind::InvalidData, e.utf8_error());
            fields_reset_with_buf(fields, e.into_bytes());
            Err(err)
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
        &mut bounds.reference_sequence_name_end,
        &mut bounds.variant_start_end,
        &mut bounds.ids_end,
        &mut bounds.reference_bases_end,
        &mut bounds.alternate_bases_end,
        &mut bounds.quality_score_end,
        &mut bounds.filters_end,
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

            bounds.info_end = i;
            start = i + 1;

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

            bounds.samples_keys_end = i;
            validate_sample_fields(&src[i + 1..], is_eol)?;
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

            bounds.info_end = src.len();
            bounds.samples_keys_end = src.len();
        }
    }

    Ok(())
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

fn validate_sample_fields(fields: &[u8], is_eol: bool) -> io::Result<()> {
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

fn fields_reset_with_buf(fields: &mut Fields, mut buf: Vec<u8>) {
    buf.clear();

    // SAFETY: `buf` is empty.
    fields.buf = String::from_utf8(buf).unwrap();

    fields.reset();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::fields::Bounds;

    #[test]
    fn test_read_record() -> io::Result<()> {
        let mut record = Record::default();

        assert_eq!(read_record(&mut io::empty(), &mut record)?, 0);

        read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\n"[..], &mut record)?;
        assert_eq!(record, Record::default());

        read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\r\n"[..], &mut record)?;
        assert_eq!(record, Record::default());

        read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t."[..], &mut record)?;
        assert_eq!(record, Record::default());

        read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t.\n"[..], &mut record)?;
        assert_eq!(record.fields().buf, ".\t1\t.\tN\t.\t.\t.\t.\tGT\t.");
        assert_eq!(
            record.fields().bounds,
            Bounds {
                samples_keys_end: 18,
                ..Default::default()
            }
        );

        assert!(matches!(
            read_record(&mut &b"\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b"\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b".\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof,
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof,
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
           read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\t\t.\n"[..], &mut record),
           Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t.\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t.\t\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t.\t\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t.\t\t.\t"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            read_record(&mut &b".\t1\t.\tN\t.\t.\t.\t.\tGT\t.\t\t.\n"[..], &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
