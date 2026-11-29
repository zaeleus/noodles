pub mod array;

use std::borrow::Cow;

use noodles_sam as sam;

pub use self::array::Array;
use bstr::BStr;

#[derive(Clone, Debug, PartialEq)]
pub enum Value<'c> {
    Character(u8),
    Int8(i8),
    UInt8(u8),
    Int16(i16),
    UInt16(u16),
    Int32(i32),
    UInt32(u32),
    Float(f32),
    String(Cow<'c, BStr>),
    Hex(Cow<'c, BStr>),
    Array(Array<'c>),
}

impl<'c> From<&'c Value<'c>> for sam::alignment::record::data::field::Value<'c> {
    fn from(value: &'c Value<'c>) -> Self {
        match value {
            Value::Character(c) => Self::Character(*c),
            Value::Int8(n) => Self::Int8(*n),
            Value::UInt8(n) => Self::UInt8(*n),
            Value::Int16(n) => Self::Int16(*n),
            Value::UInt16(n) => Self::UInt16(*n),
            Value::Int32(n) => Self::Int32(*n),
            Value::UInt32(n) => Self::UInt32(*n),
            Value::Float(n) => Self::Float(*n),
            Value::String(s) => Self::String(s),
            Value::Hex(s) => Self::Hex(s),
            Value::Array(array) => Self::Array(array.into()),
        }
    }
}

impl From<&Value<'_>> for sam::alignment::record_buf::data::field::Value {
    fn from(value: &Value<'_>) -> Self {
        match value {
            Value::Character(c) => Self::Character(*c),
            Value::Int8(n) => Self::Int8(*n),
            Value::UInt8(n) => Self::UInt8(*n),
            Value::Int16(n) => Self::Int16(*n),
            Value::UInt16(n) => Self::UInt16(*n),
            Value::Int32(n) => Self::Int32(*n),
            Value::UInt32(n) => Self::UInt32(*n),
            Value::Float(n) => Self::Float(*n),
            Value::String(s) => Self::String((**s).to_owned()),
            Value::Hex(s) => Self::Hex((**s).to_owned()),
            Value::Array(array) => Self::Array(array.into()),
        }
    }
}
