pub mod field;

pub(crate) use self::field::read_field;
use self::field::read_field_into;

use std::{error, fmt};

use noodles_sam::alignment::{
    record::data::field::Tag,
    record_buf::{Data, data::field::Value},
};

/// An error when raw BAM record data fail to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DecodeError {
    /// A tag is duplicated.
    DuplicateTag(Tag),
    /// A field is invalid.
    InvalidField(field::DecodeError),
}

impl error::Error for DecodeError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::DuplicateTag(_) => None,
            Self::InvalidField(e) => Some(e),
        }
    }
}

impl fmt::Display for DecodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateTag(tag) => write!(f, "duplicate tag: {tag:?}"),
            Self::InvalidField(e) => {
                write!(f, "invalid field")?;

                if let Some(tag) = e.tag() {
                    write!(f, ": {tag:?}")?;
                }

                Ok(())
            }
        }
    }
}

pub(crate) fn read_data(src: &mut &[u8], data: &mut Data) -> Result<(), DecodeError> {
    let fields = data.as_mut_vec();
    let mut len = 0;

    let result = read_fields(src, fields, &mut len);
    fields.truncate(len);

    result
}

// This overwrites existing fields to reuse their allocations.
fn read_fields(
    src: &mut &[u8],
    fields: &mut Vec<(Tag, Value)>,
    len: &mut usize,
) -> Result<(), DecodeError> {
    while !src.is_empty() {
        if let Some(field) = fields.get_mut(*len) {
            read_field_into(src, field).map_err(DecodeError::InvalidField)?;
        } else {
            fields.push(read_field(src).map_err(DecodeError::InvalidField)?);
        }

        let (prev_fields, [(tag, _), ..]) = fields.split_at(*len) else {
            unreachable!();
        };

        if prev_fields.iter().any(|(t, _)| t == tag) {
            return Err(DecodeError::DuplicateTag(*tag));
        }

        *len += 1;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_data() -> Result<(), DecodeError> {
        use noodles_sam::alignment::record_buf::data::field::Value;

        fn t(mut src: &[u8], actual: &mut Data, expected: &Data) -> Result<(), DecodeError> {
            read_data(&mut src, actual)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        let mut buf = Data::default();

        let expected = Data::default();
        t(&[], &mut buf, &expected)?;

        let expected = [(Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1))]
            .into_iter()
            .collect();

        t(
            &[b'N', b'H', b'C', 0x01], // NH:C:1
            &mut buf,
            &expected,
        )?;

        let expected = [
            (Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1)),
            (Tag::READ_GROUP, Value::from("rg0")),
        ]
        .into_iter()
        .collect();

        t(
            &[
                b'N', b'H', b'C', 0x01, // NH:C:1
                b'R', b'G', b'Z', b'r', b'g', b'0', 0x00, // RG:Z:rg0
            ],
            &mut buf,
            &expected,
        )?;

        let data = [
            b'N', b'H', b'C', 0x01, // NH:C:1
            b'N', b'H', b'C', 0x01, // NH:C:1
        ];
        let mut src = &data[..];
        assert_eq!(
            read_data(&mut src, &mut buf),
            Err(DecodeError::DuplicateTag(Tag::ALIGNMENT_HIT_COUNT))
        );

        Ok(())
    }

    #[test]
    fn test_read_data_with_existing_fields() -> Result<(), DecodeError> {
        let mut data: Data = [
            (Tag::READ_GROUP, Value::from("rg0")),
            (Tag::ALIGNMENT_HIT_COUNT, Value::from(1)),
            (Tag::COMMENT, Value::from("noodles")),
        ]
        .into_iter()
        .collect();

        let mut src = &b"COZnd\x00RGZrg1\x00"[..];
        read_data(&mut src, &mut data)?;
        let expected = [
            (Tag::COMMENT, Value::from("nd")),
            (Tag::READ_GROUP, Value::from("rg1")),
        ]
        .into_iter()
        .collect();
        assert_eq!(data, expected);

        let mut src = &b"NHC\x01NHC\x02"[..];
        assert_eq!(
            read_data(&mut src, &mut data),
            Err(DecodeError::DuplicateTag(Tag::ALIGNMENT_HIT_COUNT))
        );

        read_data(&mut &[][..], &mut data)?;
        assert!(data.is_empty());

        Ok(())
    }
}
