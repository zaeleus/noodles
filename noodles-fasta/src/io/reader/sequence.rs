//! Sequence reader.

use std::io::{self, BufRead, Read};

use memchr::memchr_iter;

use super::DEFINITION_PREFIX;

const LINE_FEED: u8 = b'\n';
const CARRIAGE_RETURN: u8 = b'\r';

/// A sequence reader.
///
/// This is used for lower-level reading of the sequence. It implements [`Read`] and [`BufRead`] to
/// return raw bases sans newlines. It reads up to the next record definition or EOF.
///
/// This is created by calling [`super::Reader::sequence_reader`].
pub struct Reader<'r, R> {
    inner: &'r mut R,
}

impl<'r, R> Reader<'r, R>
where
    R: BufRead,
{
    pub(super) fn new(inner: &'r mut R) -> Self {
        Self { inner }
    }
}

impl<R> Read for Reader<'_, R>
where
    R: BufRead,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut src = self.fill_buf()?;
        let amt = src.read(buf)?;
        self.consume(amt);
        Ok(amt)
    }

    fn read_to_end(&mut self, buf: &mut Vec<u8>) -> io::Result<usize> {
        read_sequence(self.inner, buf)
    }
}

impl<R> BufRead for Reader<'_, R>
where
    R: BufRead,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        use memchr::memchr;

        consume_empty_lines(&mut self.inner)?;

        let src = self.inner.fill_buf()?;

        let is_eof = src.is_empty();
        let is_end_of_sequence = || src[0] == DEFINITION_PREFIX;

        if is_eof || is_end_of_sequence() {
            return Ok(&[]);
        }

        let line = match memchr(LINE_FEED, src) {
            Some(i) => &src[..i],
            None => src,
        };

        if line.ends_with(&[CARRIAGE_RETURN]) {
            let end = line.len() - 1;
            Ok(&line[..end])
        } else {
            Ok(line)
        }
    }

    fn consume(&mut self, amt: usize) {
        self.inner.consume(amt);
    }
}

fn consume_empty_lines<R>(reader: &mut R) -> io::Result<()>
where
    R: BufRead,
{
    loop {
        let mut is_newline = false;

        if reader.fill_buf()?.starts_with(&[CARRIAGE_RETURN]) {
            is_newline = true;
            reader.consume(1);
        }

        if reader.fill_buf()?.starts_with(&[LINE_FEED]) {
            is_newline = true;
            reader.consume(1);
        }

        if !is_newline {
            break;
        }
    }

    Ok(())
}

pub(super) fn read_sequence<R>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<usize>
where
    R: BufRead,
{
    let start_len = dst.len();
    let mut is_start_of_line = true;

    loop {
        let src = reader.fill_buf()?;

        if src.is_empty() {
            break;
        }

        let (len, is_end_of_sequence) = read_sequence_inner(src, dst, &mut is_start_of_line);
        reader.consume(len);

        if is_end_of_sequence {
            break;
        }
    }

    Ok(dst.len() - start_len)
}

enum Line<'a> {
    Definition,
    Sequence(&'a [u8]),
}

fn read_sequence_inner(
    src: &[u8],
    dst: &mut Vec<u8>,
    is_start_of_line: &mut bool,
) -> (usize, bool) {
    let mut start = 0;

    for end in memchr_iter(LINE_FEED, src) {
        match parse_line(&src[start..end], *is_start_of_line) {
            Line::Definition => return (start, true),
            Line::Sequence(line) => dst.extend(line),
        }

        start = end + 1;
        *is_start_of_line = true;
    }

    if start < src.len() {
        match parse_line(&src[start..], *is_start_of_line) {
            Line::Definition => return (start, true),
            Line::Sequence(line) if !line.is_empty() => {
                dst.extend(line);
                *is_start_of_line = false;
            }
            Line::Sequence(_) => {}
        }
    }

    (src.len(), false)
}

fn parse_line(line: &[u8], is_start_of_line: bool) -> Line<'_> {
    if is_start_of_line && line.starts_with(&[DEFINITION_PREFIX]) {
        Line::Definition
    } else {
        let line = line.strip_suffix(&[CARRIAGE_RETURN]).unwrap_or(line);
        Line::Sequence(line)
    }
}

pub(super) fn read_sequence_limit<R>(
    reader: &mut R,
    max_bases: usize,
    dst: &mut Vec<u8>,
) -> io::Result<usize>
where
    R: BufRead,
{
    let start_len = dst.len();
    let mut remaining_bases = max_bases;
    let mut is_start_of_line = true;

    while remaining_bases > 0 {
        let src = reader.fill_buf()?;

        if src.is_empty() {
            break;
        }

        let end = src.len().min(remaining_bases.saturating_add(1));
        let buf = &src[..end];

        let (len, is_end_of_sequence) =
            read_sequence_limit_inner(buf, dst, &mut remaining_bases, &mut is_start_of_line);

        reader.consume(len);

        if is_end_of_sequence {
            break;
        }
    }

    Ok(dst.len() - start_len)
}

fn read_sequence_limit_inner(
    src: &[u8],
    dst: &mut Vec<u8>,
    remaining_bases: &mut usize,
    is_start_of_line: &mut bool,
) -> (usize, bool) {
    let mut start = 0;

    for end in memchr_iter(LINE_FEED, src) {
        match parse_line(&src[start..end], *is_start_of_line) {
            Line::Definition => return (start, true),
            Line::Sequence(line) => {
                let n = line.len().min(*remaining_bases);
                dst.extend(&line[..n]);
                *remaining_bases -= n;

                if *remaining_bases == 0 {
                    return (start + n, true);
                }
            }
        }

        start = end + 1;
        *is_start_of_line = true;
    }

    if start < src.len() {
        match parse_line(&src[start..], *is_start_of_line) {
            Line::Definition => return (start, true),
            Line::Sequence(line) if !line.is_empty() => {
                let n = line.len().min(*remaining_bases);
                dst.extend(&line[..n]);
                *remaining_bases -= n;

                if *remaining_bases == 0 {
                    return (start + n, true);
                }

                *is_start_of_line = false;
            }
            Line::Sequence(_) => {}
        }
    }

    (src.len(), false)
}

pub(super) const MAX_BUF_SIZE: usize = 256 * 1024;

pub(super) fn read_sequence_strided<R>(
    reader: &mut R,
    buf: &mut Vec<u8>,
    start: usize,
    len: usize,
    line_base_count: usize,
    line_width: usize,
    dst: &mut Vec<u8>,
) -> io::Result<usize>
where
    R: Read,
{
    if len == 0 {
        return Ok(0);
    }

    let start_len = dst.len();
    let buf_size = (MAX_BUF_SIZE / line_width) * line_width;

    let mut offset = start % line_base_count;

    let newline_count = (offset + len - 1) / line_base_count;
    let newline_len = line_width - line_base_count;

    let mut remaining = newline_count
        .checked_mul(newline_len)
        .and_then(|n| n.checked_add(len))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid line width"))?;

    while remaining > 0 {
        let n = remaining.min(buf_size - offset);
        let buf_end = offset + n;

        if buf.len() < buf_end {
            buf.resize(buf_end, 0);
        }

        reader.read_exact(&mut buf[offset..buf_end])?;

        for line in buf[..buf_end].chunks(line_width) {
            let end = line.len().min(line_base_count);
            dst.extend(&line[offset..end]);
            offset = 0;
        }

        remaining -= n;
    }

    Ok(dst.len() - start_len)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_sequence() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, mut reader: &[u8], expected: &[u8]) -> io::Result<()> {
            buf.clear();
            read_sequence(&mut reader, buf)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, b"ACGT\n", b"ACGT")?;
        t(&mut buf, b"ACGT\n>sq1\n", b"ACGT")?;
        t(&mut buf, b"ACGT\n\nACGT\nAC\n\n", b"ACGTACGTAC")?;

        t(&mut buf, b"ACGT\r\n", b"ACGT")?;
        t(&mut buf, b"ACGT\r\n>sq1\r\n", b"ACGT")?;
        t(&mut buf, b"ACGT\r\n\r\nACGT\r\nAC\r\n\r\n", b"ACGTACGTAC")?;

        Ok(())
    }

    #[test]
    fn test_read_sequence_limit() -> io::Result<()> {
        fn t(
            buf: &mut Vec<u8>,
            mut reader: &[u8],
            max_bases: usize,
            expected: &[u8],
        ) -> io::Result<()> {
            buf.clear();
            read_sequence_limit(&mut reader, max_bases, buf)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, b"ACGT\n", 4, b"ACGT")?;
        t(&mut buf, b"ACGT\n>sq0\n", 4, b"ACGT")?;
        t(&mut buf, b"ACGT\nACGT\nAC\n", 10, b"ACGTACGTAC")?;

        t(&mut buf, b"ACGT\n", 2, b"AC")?;
        t(&mut buf, b"ACGT\n>sq0\n", 2, b"AC")?;
        t(&mut buf, b"ACGT\nACGT\nAC", 2, b"AC")?;

        t(&mut buf, b"ACGT\n", 5, b"ACGT")?;
        t(&mut buf, b"ACGT\n>sq0\n", 5, b"ACGT")?;
        t(&mut buf, b"ACGT\nACGT\nAC", 5, b"ACGTA")?;

        t(&mut buf, b"ACGT\n", 5, b"ACGT")?;
        t(&mut buf, b"ACGT\r\n>sq0\r\n", 5, b"ACGT")?;
        t(&mut buf, b"ACGT\r\nACGT\r\nAC\r\n", 5, b"ACGTA")?;

        Ok(())
    }

    #[test]
    fn test_read_sequence_strided() -> io::Result<()> {
        fn t(
            dst: &mut Vec<u8>,
            src: &[u8],
            start: usize,
            len: usize,
            line_base_count: usize,
            line_width: usize,
            expected: &[u8],
        ) -> io::Result<()> {
            dst.clear();

            let pos = (start / line_base_count) * line_width + (start % line_base_count);
            let mut buf = Vec::new();

            read_sequence_strided(
                &mut &src[pos..],
                &mut buf,
                start,
                len,
                line_base_count,
                line_width,
                dst,
            )?;

            assert_eq!(dst, expected);

            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, b"ACGT\n", 0, 4, 4, 5, b"ACGT")?;
        t(&mut buf, b"ACGT\n", 2, 2, 4, 5, b"GT")?;
        t(&mut buf, b"ACGT\nACGT\nAC\n", 3, 6, 4, 5, b"TACGTA")?;

        t(&mut buf, b"ACGT\r\nACGT\r\nAC\r\n", 3, 6, 4, 6, b"TACGTA")?;

        assert!(matches!(
            read_sequence_strided(
                &mut io::empty(),
                &mut Vec::new(),
                0,
                usize::MAX,
                1,
                MAX_BUF_SIZE,
                &mut Vec::new(),
            ),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
