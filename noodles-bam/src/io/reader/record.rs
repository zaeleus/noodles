use std::{
    io::{self, Read},
    ops::Range,
};

pub(crate) const MIN_BUF_LENGTH: usize = 32;

pub(super) fn read_record<R>(reader: &mut R, buf: &mut Vec<u8>) -> io::Result<usize>
where
    R: Read,
{
    let Some(block_size) = read_block_size(reader)? else {
        return Ok(0);
    };

    if block_size < MIN_BUF_LENGTH {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    if block_size > buf.len() {
        buf.resize(block_size, 0);
    }

    let dst = &mut buf[..block_size];
    reader.read_exact(dst)?;

    validate(dst)?;

    Ok(block_size)
}

fn read_block_size<R>(reader: &mut R) -> io::Result<Option<usize>>
where
    R: Read,
{
    let mut buf = [0; size_of::<u32>()];

    match read_exact_or_eof(reader, &mut buf)? {
        0 => Ok(None),
        _ => {
            let n = u32::from_le_bytes(buf);

            usize::try_from(n)
                .map(Some)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }
}

fn read_exact_or_eof<R>(reader: &mut R, mut buf: &mut [u8]) -> io::Result<usize>
where
    R: Read,
{
    let mut bytes_read = 0;

    while !buf.is_empty() {
        match reader.read(buf) {
            Ok(0) => break,
            Ok(n) => {
                buf = &mut buf[n..];
                bytes_read += n;
            }
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }

    if bytes_read > 0 && !buf.is_empty() {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "failed to fill whole buffer",
        ))
    } else {
        Ok(bytes_read)
    }
}

pub(crate) fn validate(src: &[u8]) -> io::Result<()> {
    const NAME_LENGTH_INDEX: usize = 8;
    const CIGAR_OP_COUNT_RANGE: Range<usize> = 12..14;
    const READ_LENGTH_RANGE: Range<usize> = 16..20;

    if src.len() < MIN_BUF_LENGTH {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    let name_len = usize::from(src[NAME_LENGTH_INDEX]);

    // The name includes at least its NUL terminator.
    if name_len == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid read name length",
        ));
    }

    let buf = &src[CIGAR_OP_COUNT_RANGE];
    // SAFETY: `buf.len() == size_of::<u16>()`.
    let cigar_op_count = usize::from(u16::from_le_bytes(buf.try_into().unwrap()));

    let buf = &src[READ_LENGTH_RANGE];
    // SAFETY: `buf.len() == size_of::<u32>()`.
    let base_count = usize::try_from(u32::from_le_bytes(buf.try_into().unwrap()))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    let quality_scores_end = MIN_BUF_LENGTH
        + name_len
        + (cigar_op_count * size_of::<u32>())
        + base_count.div_ceil(2)
        + base_count;

    if src.len() < quality_scores_end {
        Err(io::Error::from(io::ErrorKind::UnexpectedEof))
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_validate_with_a_zero_name_length() {
        let mut src = [0; MIN_BUF_LENGTH];
        assert!(matches!(
            validate(&src),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        src[8] = 1; // l_read_name
        assert!(matches!(
            validate(&src),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }

    #[test]
    fn test_read_record_with_zero_block_size() {
        let mut buf = Vec::new();

        assert!(matches!(
            read_record(&mut &[0x00, 0x00, 0x00, 0x00][..], &mut buf),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }

    #[test]
    fn test_read_block_size() -> io::Result<()> {
        assert_eq!(
            read_block_size(&mut &[0x08, 0x00, 0x00, 0x00][..])?,
            Some(8)
        );

        assert_eq!(
            read_block_size(&mut &[0x00, 0x00, 0x00, 0x00][..])?,
            Some(0)
        );

        assert!(read_block_size(&mut &[][..])?.is_none());

        assert!(matches!(
            read_block_size(&mut &[0x08][..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
