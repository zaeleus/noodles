mod values;

use noodles_sam as sam;

pub use self::values::Values;

#[derive(Clone, Debug, PartialEq)]
pub enum Array<'c> {
    Int8(Values<'c, i8>),
    UInt8(Values<'c, u8>),
    Int16(Values<'c, i16>),
    UInt16(Values<'c, u16>),
    Int32(Values<'c, i32>),
    UInt32(Values<'c, u32>),
    Float(Values<'c, f32>),
}

impl<'c> From<&'c Array<'c>> for sam::alignment::record::data::field::value::Array<'c> {
    fn from(array: &'c Array<'c>) -> Self {
        use noodles_sam::alignment::record::data::field::value::array::Values;

        match array {
            Array::Int8(values) => Self::Int8(Values::bytes(values.as_bytes())),
            Array::UInt8(values) => Self::UInt8(Values::bytes(values.as_bytes())),
            Array::Int16(values) => Self::Int16(Values::bytes(values.as_bytes())),
            Array::UInt16(values) => Self::UInt16(Values::bytes(values.as_bytes())),
            Array::Int32(values) => Self::Int32(Values::bytes(values.as_bytes())),
            Array::UInt32(values) => Self::UInt32(Values::bytes(values.as_bytes())),
            Array::Float(values) => Self::Float(Values::bytes(values.as_bytes())),
        }
    }
}

impl From<&Array<'_>> for sam::alignment::record_buf::data::field::value::Array {
    fn from(array: &Array<'_>) -> Self {
        match array {
            Array::Int8(values) => Self::Int8(values.into()),
            Array::UInt8(values) => Self::UInt8(values.into()),
            Array::Int16(values) => Self::Int16(values.into()),
            Array::UInt16(values) => Self::UInt16(values.into()),
            Array::Int32(values) => Self::Int32(values.into()),
            Array::UInt32(values) => Self::UInt32(values.into()),
            Array::Float(values) => Self::Float(values.into()),
        }
    }
}
