use std::{
    error, fmt,
    io::{self, Write},
};

use crate::{Header, header::FileFormat};

const VCF_4_3: FileFormat = FileFormat::new(4, 3);

/// An error returned when an info field key fails to write.
#[derive(Debug)]
pub enum WriteError {
    /// I/O error.
    Io(io::Error),
    /// The input is invalid.
    Invalid(String),
}

impl error::Error for WriteError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::Invalid(_) => None,
        }
    }
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(_) => write!(f, "I/O error"),
            Self::Invalid(s) => write!(f, "invalid input: {s}"),
        }
    }
}

pub(super) fn write_key<W>(writer: &mut W, header: &Header, key: &str) -> Result<(), WriteError>
where
    W: Write,
{
    if is_valid(header.file_format(), key) {
        writer.write_all(key.as_bytes()).map_err(WriteError::Io)
    } else {
        Err(WriteError::Invalid(key.into()))
    }
}

fn is_valid(file_format: FileFormat, s: &str) -> bool {
    use crate::variant::record::info::field::key;

    fn is_valid_char(c: char) -> bool {
        c.is_ascii_alphanumeric() || matches!(c, '_' | '.')
    }

    if file_format < VCF_4_3 {
        !s.is_empty()
            && !s
                .chars()
                .any(|c| c.is_whitespace() || matches!(c, ';' | '=' | ','))
    } else {
        // § 1.6.1.8 "Fixed fields: INFO" (2023-08-23): "`^([A-Za-z_][0-9A-Za-z_.]*|1000G)$`".
        let mut chars = s.chars();

        let is_valid_first_char = chars
            .next()
            .map(|c| c.is_ascii_alphabetic() || c == '_')
            .unwrap_or_default();

        (is_valid_first_char && chars.all(is_valid_char)) || s == key::IS_IN_1000_GENOMES
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const VCF_4_2: FileFormat = FileFormat::new(4, 2);

    #[test]
    fn test_write_key() -> Result<(), WriteError> {
        fn t(
            buf: &mut Vec<u8>,
            header: &Header,
            key: &str,
            expected: &[u8],
        ) -> Result<(), WriteError> {
            buf.clear();
            write_key(buf, header, key)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let header = Header::builder().set_file_format(VCF_4_2).build();

        t(&mut buf, &header, "NS", b"NS")?;
        t(&mut buf, &header, "13", b"13")?;

        buf.clear();
        assert!(matches!(
            write_key(&mut buf, &header, "A A"),
            Err(WriteError::Invalid(s)) if s == "A A"
        ));

        let header = Header::builder().set_file_format(VCF_4_3).build();

        t(&mut buf, &header, "NS", b"NS")?;

        buf.clear();
        assert!(matches!(
            write_key(&mut buf, &header, "13"),
            Err(WriteError::Invalid(s)) if s == "13"
        ));

        buf.clear();
        assert!(matches!(
            write_key(&mut buf, &header, "A A"),
            Err(WriteError::Invalid(s)) if s == "A A"
        ));

        Ok(())
    }

    #[test]
    fn test_is_valid() {
        assert!(is_valid(VCF_4_2, "NS"));
        assert!(is_valid(VCF_4_2, "MQ0"));
        assert!(is_valid(VCF_4_2, "1000G"));
        assert!(is_valid(VCF_4_2, "13"));

        assert!(!is_valid(VCF_4_2, ""));
        assert!(!is_valid(VCF_4_2, "\t"));
        assert!(!is_valid(VCF_4_2, ";"));
        assert!(!is_valid(VCF_4_2, "="));
        assert!(!is_valid(VCF_4_2, ","));
        assert!(!is_valid(VCF_4_2, "A A"));

        assert!(is_valid(VCF_4_3, "NS"));
        assert!(is_valid(VCF_4_3, "MQ0"));
        assert!(is_valid(VCF_4_3, "1000G"));

        assert!(!is_valid(VCF_4_3, ""));
        assert!(!is_valid(VCF_4_3, "\t"));
        assert!(!is_valid(VCF_4_3, ";"));
        assert!(!is_valid(VCF_4_3, "="));
        assert!(!is_valid(VCF_4_3, ","));
        assert!(!is_valid(VCF_4_3, "13"));
        assert!(!is_valid(VCF_4_3, "A A"));
    }
}
