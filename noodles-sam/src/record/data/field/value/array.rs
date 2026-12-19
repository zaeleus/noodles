mod subtype;

use std::io;

use self::subtype::parse_subtype;
use crate::alignment::record::data::field::value::{
    Array,
    array::{Subtype, Values},
};

pub(super) fn parse_array<'a>(src: &mut &'a [u8]) -> io::Result<Array<'a>> {
    use super::parse_string;

    let mut buf = parse_string(src).as_ref();

    let subtype = parse_subtype(&mut buf)?;

    if !buf.is_empty() {
        consume_delimiter(&mut buf)?;

        if buf.is_empty() {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
    }

    match subtype {
        Subtype::Int8 => Ok(Array::Int8(Values::string(buf))),
        Subtype::UInt8 => Ok(Array::UInt8(Values::string(buf))),
        Subtype::Int16 => Ok(Array::Int16(Values::string(buf))),
        Subtype::UInt16 => Ok(Array::UInt16(Values::string(buf))),
        Subtype::Int32 => Ok(Array::Int32(Values::string(buf))),
        Subtype::UInt32 => Ok(Array::UInt32(Values::string(buf))),
        Subtype::Float => Ok(Array::Float(Values::string(buf))),
    }
}

fn consume_delimiter(src: &mut &[u8]) -> io::Result<()> {
    const DELIMITER: u8 = b',';

    if let Some((b, rest)) = src.split_first() {
        if *b == DELIMITER {
            *src = rest;
            Ok(())
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid delimiter",
            ))
        }
    } else {
        Err(io::Error::from(io::ErrorKind::UnexpectedEof))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_array() -> io::Result<()> {
        assert!(matches!(parse_array(&mut &b"c,0"[..])?, Array::Int8(_)));
        assert!(matches!(parse_array(&mut &b"C,0"[..])?, Array::UInt8(_)));
        assert!(matches!(parse_array(&mut &b"s,0"[..])?, Array::Int16(_)));
        assert!(matches!(parse_array(&mut &b"S,0"[..])?, Array::UInt16(_)));
        assert!(matches!(parse_array(&mut &b"i,0"[..])?, Array::Int32(_)));
        assert!(matches!(parse_array(&mut &b"I,0"[..])?, Array::UInt32(_)));
        assert!(matches!(parse_array(&mut &b"f,0"[..])?, Array::Float(_)));

        assert!(matches!(parse_array(&mut &b"C"[..])?, Array::UInt8(_)));

        assert!(matches!(
            parse_array(&mut &b""[..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            parse_array(&mut &b"\t"[..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            parse_array(&mut &b"C,"[..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            parse_array(&mut &b"C0"[..]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
