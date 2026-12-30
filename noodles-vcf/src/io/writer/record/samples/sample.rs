mod value;

use std::{
    error, fmt,
    io::{self, Write},
};

use self::value::write_value;
use crate::{
    Header,
    io::writer::record::MISSING,
    variant::record::samples::{Definition, Sample, Series},
};

/// An error returned when a record sample fails to write.
#[derive(Debug)]
pub enum WriteError {
    /// I/O error.
    Io(io::Error),
    /// A value is invalid.
    InvalidValue(value::WriteError),
}

impl error::Error for WriteError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::InvalidValue(e) => Some(e),
        }
    }
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(_) => write!(f, "I/O error"),
            Self::InvalidValue(_) => write!(f, "invalid value"),
        }
    }
}

pub(super) fn write_sample<W, S>(
    writer: &mut W,
    header: &Header,
    sample: S,
    definitions: &[Definition],
) -> Result<(), WriteError>
where
    W: Write,
    S: Sample,
{
    let mut is_empty = true;

    for (i, result) in sample
        .values_with_definitions(header, definitions)
        .enumerate()
    {
        let value = result.map_err(WriteError::Io)?;

        if i > 0 {
            write_separator(writer)?;
        }

        match value {
            Some(v) => write_value(writer, header, &v).map_err(WriteError::InvalidValue)?,
            None => writer.write_all(MISSING).map_err(WriteError::Io)?,
        }

        is_empty = false;
    }

    if is_empty {
        writer.write_all(MISSING).map_err(WriteError::Io)?;
    }

    Ok(())
}

pub(super) fn write_column_major_sample<W, S>(
    writer: &mut W,
    header: &Header,
    columns: &[S],
    definitions: &[Definition],
    sample_index: usize,
) -> Result<(), WriteError>
where
    W: Write,
    S: Series,
{
    if columns.is_empty() {
        writer.write_all(MISSING).map_err(WriteError::Io)?;
        return Ok(());
    }

    for (i, (series, &definition)) in columns.iter().zip(definitions).enumerate() {
        if i > 0 {
            write_separator(writer)?;
        }

        let value = series
            .get_with_definition(header, definition, sample_index)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing value"))
            .map_err(WriteError::Io)?
            .transpose()
            .map_err(WriteError::Io)?;

        match value {
            Some(v) => write_value(writer, header, &v).map_err(WriteError::InvalidValue)?,
            None => writer.write_all(MISSING).map_err(WriteError::Io)?,
        }
    }

    Ok(())
}

fn write_separator<W>(writer: &mut W) -> Result<(), WriteError>
where
    W: Write,
{
    const SEPARATOR: &[u8] = b":";
    writer.write_all(SEPARATOR).map_err(WriteError::Io)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::{
        record::samples::keys::key,
        record_buf::samples::{Sample as SampleBuf, sample::Value},
    };

    #[test]
    fn test_write_sample() -> Result<(), WriteError> {
        fn t(
            buf: &mut Vec<u8>,
            header: &Header,
            sample: SampleBuf,
            expected: &[u8],
        ) -> Result<(), WriteError> {
            buf.clear();
            write_sample(buf, header, sample, &[])?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let header = Header::default();
        let mut buf = Vec::new();

        let keys = [String::from(key::GENOTYPE)].into_iter().collect();
        let values = [Some(Value::from("0|0"))];
        let sample = SampleBuf::new(&keys, &values);
        t(&mut buf, &header, sample, b"0|0")?;

        let keys = [
            String::from(key::GENOTYPE),
            String::from(key::CONDITIONAL_GENOTYPE_QUALITY),
        ]
        .into_iter()
        .collect();
        let values = [Some(Value::from("0|0")), Some(Value::from(8))];
        let sample = SampleBuf::new(&keys, &values);
        t(&mut buf, &header, sample, b"0|0:8")?;

        let keys = [String::from(key::GENOTYPE)].into_iter().collect();
        let values = [];
        let sample = SampleBuf::new(&keys, &values);
        t(&mut buf, &header, sample, b".")?;

        Ok(())
    }
}
