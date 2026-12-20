//! Variant record info field array value.

use std::{borrow::Cow, fmt, io};

pub use crate::variant::record::value::array::Values;

/// A variant record info field array value.
#[derive(Clone, Copy)]
pub enum Array<'a> {
    /// A 32-bit integer array.
    Integer(Values<'a, i32>),
    /// A single-precision floating-point array..
    Float(Values<'a, f32>),
    /// A character array.
    Character(Values<'a, char>),
    /// A string array.
    String(Values<'a, Cow<'a, str>>),
}

impl fmt::Debug for Array<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Integer(values) => f.debug_list().entries(values.iter()).finish(),
            Self::Float(values) => f.debug_list().entries(values.iter()).finish(),
            Self::Character(values) => f.debug_list().entries(values.iter()).finish(),
            Self::String(values) => f.debug_list().entries(values.iter()).finish(),
        }
    }
}

impl<'a> TryFrom<Array<'a>> for crate::variant::record_buf::info::field::value::Array {
    type Error = io::Error;

    fn try_from(array: Array<'a>) -> Result<Self, Self::Error> {
        match array {
            Array::Integer(values) => values.iter().collect::<Result<_, _>>().map(Self::Integer),
            Array::Float(values) => values.iter().collect::<Result<_, _>>().map(Self::Float),
            Array::Character(values) => {
                values.iter().collect::<Result<_, _>>().map(Self::Character)
            }
            Array::String(values) => values
                .iter()
                .map(|result| result.map(|value| value.map(String::from)))
                .collect::<Result<_, _>>()
                .map(Self::String),
        }
    }
}
