use std::{borrow::Cow, io, ops::Range};

use bstr::{BStr, ByteSlice};
use noodles_sam::alignment::record::data::field::{Tag, Type};

use super::ExternalDataReaders;
use crate::{
    container::compression_header::{
        Encoding, encoding::codec::ByteArray, preservation_map::tag_sets,
    },
    io::BitReader,
    record::data::field::{
        Value,
        value::{Array, array::Values},
    },
};

const NUL: u8 = 0x00;

pub(super) struct Field<'ch> {
    tag: Tag,
    decoder: ValueDecoder<'ch>,
}

impl<'ch> Field<'ch> {
    pub(super) fn resolve(
        key: tag_sets::Key,
        encoding: &'ch Encoding<ByteArray>,
        external_data_readers: &ExternalDataReaders<'_>,
    ) -> Self {
        let encoding = super::codec::ByteArray::from_codec(encoding.get(), external_data_readers);

        let decoder = match (key.ty(), encoding) {
            (
                Type::Character,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(1),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::Character(i),
            (
                Type::Int8,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(1),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::Int8(i),
            (
                Type::UInt8,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(1),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::UInt8(i),
            (
                Type::Int16,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(2),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::Int16(i),
            (
                Type::UInt16,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(2),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::UInt16(i),
            (
                Type::Int32,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(4),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::Int32(i),
            (
                Type::UInt32,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(4),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::UInt32(i),
            (
                Type::Float,
                super::codec::ByteArray::ByteArrayLength {
                    len_codec: super::codec::Integer::Constant(4),
                    value_codec: super::codec::Byte::External(i),
                },
            ) => ValueDecoder::Float(i),
            (
                Type::String,
                super::codec::ByteArray::ByteArrayStop {
                    stop_byte,
                    reader_index,
                },
            ) => ValueDecoder::String {
                stop_byte,
                reader_index,
            },
            (
                Type::Hex,
                super::codec::ByteArray::ByteArrayStop {
                    stop_byte,
                    reader_index,
                },
            ) => ValueDecoder::Hex {
                stop_byte,
                reader_index,
            },
            (ty, encoding) => ValueDecoder::Generic { ty, encoding },
        };

        Self {
            tag: key.tag(),
            decoder,
        }
    }

    pub(super) fn tag(&self) -> Tag {
        self.tag
    }

    pub(super) fn decode<'de>(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<Value<'de>> {
        self.decoder.decode(core_data_reader, external_data_readers)
    }
}

#[derive(Clone)]
enum ValueDecoder<'ch> {
    Character(usize),
    Int8(usize),
    UInt8(usize),
    Int16(usize),
    UInt16(usize),
    Int32(usize),
    UInt32(usize),
    Float(usize),
    String {
        stop_byte: u8,
        reader_index: usize,
    },
    Hex {
        stop_byte: u8,
        reader_index: usize,
    },
    Generic {
        ty: Type,
        encoding: super::codec::ByteArray<'ch>,
    },
}

impl ValueDecoder<'_> {
    fn decode<'de>(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<Value<'de>> {
        match self {
            ValueDecoder::Character(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u8(src).map(Value::Character)
            }
            ValueDecoder::Int8(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u8(src).map(|n| Value::Int8(n as i8))
            }
            ValueDecoder::UInt8(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u8(src).map(Value::UInt8)
            }
            ValueDecoder::Int16(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u16_le(src).map(|n| Value::Int16(n as i16))
            }
            ValueDecoder::UInt16(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u16_le(src).map(Value::UInt16)
            }
            ValueDecoder::Int32(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u32_le(src).map(|n| Value::Int32(n as i32))
            }
            ValueDecoder::UInt32(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_u32_le(src).map(Value::UInt32)
            }
            ValueDecoder::Float(i) => {
                let src = external_data_readers.get_index_mut(*i);
                get_f32_le(src).map(Value::Float)
            }
            ValueDecoder::String {
                stop_byte,
                reader_index,
            } => {
                let src = external_data_readers.get_index_mut(*reader_index);
                get_string(src, *stop_byte).map(Value::String)
            }
            ValueDecoder::Hex {
                stop_byte,
                reader_index,
            } => {
                let src = external_data_readers.get_index_mut(*reader_index);
                get_string(src, *stop_byte).map(Value::Hex)
            }
            ValueDecoder::Generic { ty, encoding } => encoding
                .decode(core_data_reader, external_data_readers)
                .and_then(|src| read_value(src, *ty)),
        }
    }
}

fn get_u8(src: &mut &[u8]) -> io::Result<u8> {
    src.split_off_first().copied().ok_or_else(unexpected_eof)
}

fn get_u16_le(src: &mut &[u8]) -> io::Result<u16> {
    let (buf, rest) = src.split_first_chunk().ok_or_else(unexpected_eof)?;
    *src = rest;
    Ok(u16::from_le_bytes(*buf))
}

fn get_u32_le(src: &mut &[u8]) -> io::Result<u32> {
    let (buf, rest) = src.split_first_chunk().ok_or_else(unexpected_eof)?;
    *src = rest;
    Ok(u32::from_le_bytes(*buf))
}

fn get_f32_le(src: &mut &[u8]) -> io::Result<f32> {
    let (buf, rest) = src.split_first_chunk().ok_or_else(unexpected_eof)?;
    *src = rest;
    Ok(f32::from_le_bytes(*buf))
}

fn get_string<'de>(src: &mut &'de [u8], stop_byte: u8) -> io::Result<Cow<'de, BStr>> {
    let i = src
        .as_bstr()
        .find_byte(stop_byte)
        .ok_or_else(unexpected_eof)?;

    let (buf, rest) = src.split_at(i);
    *src = &rest[1..];

    buf.strip_suffix(&[NUL])
        .map(|s| Cow::from(s.as_bstr()))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing NUL terminator"))
}

fn read_value(src: Cow<'_, [u8]>, ty: Type) -> io::Result<Value<'_>> {
    match ty {
        Type::Character => read_u8(&src).map(Value::Character),
        Type::Int8 => read_u8(&src).map(|n| Value::Int8(n as i8)),
        Type::UInt8 => read_u8(&src).map(Value::UInt8),
        Type::Int16 => read_u16_le(&src).map(|n| Value::Int16(n as i16)),
        Type::UInt16 => read_u16_le(&src).map(Value::UInt16),
        Type::Int32 => read_u32_le(&src).map(|n| Value::Int32(n as i32)),
        Type::UInt32 => read_u32_le(&src).map(Value::UInt32),
        Type::Float => read_f32_le(&src).map(Value::Float),
        Type::String => read_string(src).map(Value::String),
        Type::Hex => read_string(src).map(Value::Hex),
        Type::Array => read_array(src).map(Value::Array),
    }
}

fn read_u8(src: &[u8]) -> io::Result<u8> {
    src.split_first()
        .map(|(n, _)| n)
        .copied()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_u16_le(src: &[u8]) -> io::Result<u16> {
    src.split_first_chunk()
        .map(|(buf, _)| u16::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_u32_le(src: &[u8]) -> io::Result<u32> {
    src.split_first_chunk()
        .map(|(buf, _)| u32::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_f32_le(src: &[u8]) -> io::Result<f32> {
    src.split_first_chunk()
        .map(|(buf, _)| f32::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_string(src: Cow<'_, [u8]>) -> io::Result<Cow<'_, BStr>> {
    match src {
        Cow::Borrowed(s) => s
            .strip_suffix(&[NUL])
            .map(|s| s.as_bstr())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing NUL terminator"))
            .map(Cow::Borrowed),
        Cow::Owned(mut s) => {
            if s.ends_with(&[NUL]) {
                s.pop();
                Ok(Cow::Owned(s.into()))
            } else {
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "missing NUL terminator",
                ))
            }
        }
    }
}

fn read_array(src: Cow<'_, [u8]>) -> io::Result<Array<'_>> {
    const LENGTH_RANGE: Range<usize> = 1..5;

    let subtype = src
        .first()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    let buf = src
        .get(LENGTH_RANGE)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;
    let n = u32::from_le_bytes(buf.try_into().unwrap());
    let len = usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    match subtype {
        b'c' => Ok(Array::Int8(Values::new(src, len))),
        b'C' => Ok(Array::UInt8(Values::new(src, len))),
        b's' => Ok(Array::Int16(Values::new(src, len))),
        b'S' => Ok(Array::UInt16(Values::new(src, len))),
        b'i' => Ok(Array::Int32(Values::new(src, len))),
        b'I' => Ok(Array::UInt32(Values::new(src, len))),
        b'f' => Ok(Array::Float(Values::new(src, len))),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid subtype",
        )),
    }
}

fn unexpected_eof() -> io::Error {
    io::Error::from(io::ErrorKind::UnexpectedEof)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_string() -> io::Result<()> {
        let s = Cow::from(b"ndls\x00");
        assert_eq!(read_string(s)?, b"ndls".as_bstr());

        let s = Cow::from(Vec::from(b"ndls\x00"));
        assert_eq!(read_string(s)?, b"ndls".as_bstr());

        let s = Cow::from(b"ndls");
        assert!(matches!(
            read_string(s),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        let s = Cow::from(Vec::from(b"ndls"));
        assert!(matches!(
            read_string(s),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
