use std::io::{self, Read};

pub(super) fn read_format_version<R>(reader: &mut R) -> io::Result<(u8, u8)>
where
    R: Read,
{
    let mut buf = [0; 2];
    reader.read_exact(&mut buf)?;
    Ok((buf[0], buf[1]))
}

pub(crate) fn validate((major, minor): (u8, u8)) -> io::Result<()> {
    if is_valid(major, minor) {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid format version: {major}.{minor}"),
        ))
    }
}

fn is_valid(major: u8, minor: u8) -> bool {
    const MAJOR: u8 = 2;
    const MIN_MINOR: u8 = 2;

    major == MAJOR && minor >= MIN_MINOR
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_format_version() -> io::Result<()> {
        assert_eq!(read_format_version(&mut &[0x02, 0x01][..])?, (2, 1));
        Ok(())
    }

    #[test]
    fn test_is_valid() {
        assert!(!is_valid(1, 0));
        assert!(!is_valid(2, 0));
        assert!(!is_valid(2, 1));
        assert!(is_valid(2, 2));
        assert!(is_valid(2, 3));
        assert!(!is_valid(3, 0));
    }
}
