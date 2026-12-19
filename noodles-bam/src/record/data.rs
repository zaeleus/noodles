//! BAM record data.

pub mod field;

use std::{borrow::Borrow, fmt, io, iter};

use noodles_sam::{
    self as sam,
    alignment::record::data::field::{Tag, Value},
};

use self::field::decode_field;

/// BAM record data.
pub struct Data<'r>(&'r [u8]);

impl<'r> Data<'r> {
    pub(crate) fn new(src: &'r [u8]) -> Self {
        Self(src)
    }

    /// Returns a byte slice of the raw data.
    pub fn as_bytes(&self) -> &'r [u8] {
        self.0
    }

    /// Returns whether there are any fields.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Returns the value of the given tag.
    pub fn get<K>(&self, tag: &K) -> Option<io::Result<Value<'r>>>
    where
        K: Borrow<[u8; 2]>,
    {
        for result in self.iter() {
            match result {
                Ok((t, value)) => {
                    if &t == tag.borrow() {
                        return Some(Ok(value));
                    }
                }
                Err(e) => return Some(Err(e)),
            };
        }

        None
    }

    /// Returns an iterator over all tag-value pairs.
    pub fn iter(&self) -> impl Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r {
        let mut src = self.0;

        iter::from_fn(move || {
            if src.is_empty() {
                None
            } else {
                match decode_field(&mut src) {
                    Ok(field) => Some(Ok(field)),
                    Err(e) => {
                        src = &[];
                        Some(Err(e))
                    }
                }
            }
        })
    }
}

impl fmt::Debug for Data<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut formatter = f.debug_map();

        for result in self.iter() {
            let (tag, value) = result.map_err(|_| fmt::Error)?;
            formatter.entry(&tag, &value);
        }

        formatter.finish()
    }
}

impl<'r> sam::alignment::record::Data<'r> for Data<'r> {
    fn is_empty(&self) -> bool {
        self.is_empty()
    }

    fn get(&self, tag: &Tag) -> Option<io::Result<Value<'r>>> {
        self.get(tag)
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r> {
        Box::new(self.iter())
    }

    fn encoding(&self) -> Option<sam::alignment::record::data::Encoding<'_>> {
        Some(sam::alignment::record::data::Encoding::TypedMapEncoded(
            self.0,
        ))
    }
}

impl AsRef<[u8]> for Data<'_> {
    fn as_ref(&self) -> &[u8] {
        self.0
    }
}

impl<'a> TryFrom<Data<'a>> for sam::alignment::record_buf::Data {
    type Error = io::Error;

    fn try_from(bam_data: Data<'a>) -> Result<Self, Self::Error> {
        use crate::record::codec::decoder::read_data;

        let mut src = bam_data.0;
        let mut sam_data = Self::default();
        read_data(&mut src, &mut sam_data)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        Ok(sam_data)
    }
}

pub(crate) fn get_raw_cigar<'a>(src: &mut &'a [u8]) -> io::Result<Option<&'a [u8]>> {
    use noodles_sam::alignment::record::data::field::Type;

    use self::field::{
        decode_tag, decode_type, decode_value,
        value::array::{decode_raw_array, decode_subtype},
    };

    fn get_array_field<'a>(src: &mut &'a [u8]) -> io::Result<Option<(Tag, &'a [u8])>> {
        let tag = decode_tag(src)?;
        let ty = decode_type(src)?;

        if ty == Type::Array {
            let subtype = decode_subtype(src)?;
            let buf = decode_raw_array(src, subtype)?;
            Ok(Some((tag, buf)))
        } else {
            decode_value(src, ty)?;
            Ok(None)
        }
    }

    while !src.is_empty() {
        if let Some((Tag::CIGAR, buf)) = get_array_field(src)? {
            return Ok(Some(buf));
        }
    }

    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_is_empty() {
        let data = Data::new(&[]);
        assert!(data.is_empty());

        let data = Data::new(&[b'N', b'H', b'C', 0x01]);
        assert!(!data.is_empty());
    }

    #[test]
    fn test_get() -> io::Result<()> {
        let data = Data::new(&[b'N', b'H', b'C', 0x01]);

        assert!(data.get(&Tag::ALIGNMENT_HIT_COUNT).is_some());
        assert!(data.get(b"NH").is_some());

        assert!(data.get(&Tag::COMMENT).is_none());

        Ok(())
    }

    #[test]
    fn test_iter() -> io::Result<()> {
        let data = Data::new(&[]);
        assert!(data.iter().next().is_none());

        let data = Data::new(&[b'N', b'H', b'C', 0x01]);
        let mut iter = data.iter();
        assert!(matches!(
            iter.next(),
            Some(Ok((Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1))))
        ));
        assert!(iter.next().is_none());

        let data = Data::new(&[
            b'N', b'H', b'C', 0x01, // NH:C:1
            b'C', b'O', b'Z', b'n', b'd', b'l', b's', 0x00, // CO:Z:ndls
        ]);
        let mut iter = data.iter();
        assert!(matches!(
            iter.next(),
            Some(Ok((Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1))))
        ));
        assert!(matches!(
            iter.next(),
            Some(Ok((Tag::COMMENT, Value::String(s)))) if s == b"ndls"
        ));
        assert!(iter.next().is_none());

        let data = Data::new(&[
            b'N', b'H', b'C', 0x01, // NH:C:1
            b'Z', b'Z', b'!', 0x00, // ZZ:!:0
        ]);
        let mut iter = data.iter();
        assert!(matches!(
            iter.next(),
            Some(Ok((Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1))))
        ));
        assert!(matches!(
            iter.next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));
        assert!(iter.next().is_none());

        Ok(())
    }
}
