/// A variant record samples field array value.
#[derive(Clone, Debug, PartialEq)]
pub enum Array {
    /// An array of 32-bit integers.
    Integer(Vec<Option<i32>>),
    /// An array of single-precision floating-points.
    Float(Vec<Option<f32>>),
    /// An array of characters.
    Character(Vec<Option<char>>),
    /// An array of strings.
    String(Vec<Option<String>>),
}

impl<'a> From<&'a Array> for crate::variant::record::samples::series::value::Array<'a> {
    fn from(array_buf: &'a Array) -> Self {
        match array_buf {
            Array::Integer(values) => Self::Integer(values.as_slice().into()),
            Array::Float(values) => Self::Float(values.as_slice().into()),
            Array::Character(values) => Self::Character(values.as_slice().into()),
            Array::String(values) => Self::String(values.as_slice().into()),
        }
    }
}
