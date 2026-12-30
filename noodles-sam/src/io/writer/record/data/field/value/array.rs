mod subtype;

use std::io::{self, Write};

use lexical_core::{FormattedSize, ToLexical};

use self::subtype::write_subtype;
use crate::{
    alignment::record::data::field::value::{Array, array::Subtype},
    io::writer::num,
};

const SEPARATOR: u8 = b',';
const BUF_SIZE: usize = 256;

pub(super) fn write_array<W>(writer: &mut W, array: &Array) -> io::Result<()>
where
    W: Write,
{
    match array {
        Array::Int8(values) => {
            write_subtype(writer, Subtype::Int8)?;
            write_integer_array_values(writer, values.iter())?;
        }
        Array::UInt8(values) => {
            write_subtype(writer, Subtype::UInt8)?;
            write_integer_array_values(writer, values.iter())?;
        }
        Array::Int16(values) => {
            write_subtype(writer, Subtype::Int16)?;
            write_integer_array_values(writer, values.iter())?;
        }
        Array::UInt16(values) => {
            write_subtype(writer, Subtype::UInt16)?;
            write_integer_array_values(writer, values.iter())?;
        }
        Array::Int32(values) => {
            write_subtype(writer, Subtype::Int32)?;
            write_integer_array_values(writer, values.iter())?;
        }
        Array::UInt32(values) => {
            write_subtype(writer, Subtype::UInt32)?;
            write_integer_array_values(writer, values.iter())?;
        }
        Array::Float(values) => {
            write_subtype(writer, Subtype::Float)?;
            write_float_array_values(writer, values.iter())?;
        }
    }

    Ok(())
}

fn write_integer_array_values<W, I, N>(writer: &mut W, values: I) -> io::Result<()>
where
    W: Write,
    I: IntoIterator<Item = io::Result<N>>,
    N: ToLexical,
{
    let max_len = size_of_val(&SEPARATOR) + N::FORMATTED_SIZE_DECIMAL;
    let mut buf = [0; BUF_SIZE];
    let mut pos = 0;

    for result in values {
        let n = result?;

        if pos + max_len > BUF_SIZE {
            writer.write_all(&buf[..pos])?;
            pos = 0;
        }

        buf[pos] = SEPARATOR;
        pos += 1;

        pos += lexical_core::write(n, &mut buf[pos..]).len();
    }

    if pos > 0 {
        writer.write_all(&buf[..pos])?;
    }

    Ok(())
}

fn write_float_array_values<W, I>(writer: &mut W, values: I) -> io::Result<()>
where
    W: Write,
    I: IntoIterator<Item = io::Result<f32>>,
{
    const MAX_LEN: usize = size_of_val(&SEPARATOR) + f32::FORMATTED_SIZE_DECIMAL;

    let mut buf = [0; BUF_SIZE];
    let mut pos = 0;

    for result in values {
        let n = result?;

        if !n.is_finite() {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "invalid float"));
        }

        if pos + MAX_LEN > BUF_SIZE {
            writer.write_all(&buf[..pos])?;
            pos = 0;
        }

        buf[pos] = SEPARATOR;
        pos += 1;

        pos += num::encode_f32(&mut buf[pos..], n);
    }

    if pos > 0 {
        writer.write_all(&buf[..pos])?;
    }

    Ok(())
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::alignment::record::data::field::value::array::Values;

    #[test]
    fn test_write_array() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, array: &Array, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_array(buf, array)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(
            &mut buf,
            &Array::Int8(Values::from(&[1, -2][..])),
            b"c,1,-2",
        )?;
        t(&mut buf, &Array::UInt8(Values::from(&[3, 5][..])), b"C,3,5")?;
        t(
            &mut buf,
            &Array::Int16(Values::from(&[8, -13][..])),
            b"s,8,-13",
        )?;
        t(
            &mut buf,
            &Array::UInt16(Values::from(&[21, 34][..])),
            b"S,21,34",
        )?;
        t(
            &mut buf,
            &Array::Int32(Values::from(&[55, -89][..])),
            b"i,55,-89",
        )?;
        t(
            &mut buf,
            &Array::UInt32(Values::from(&[144, 223][..])),
            b"I,144,223",
        )?;
        t(
            &mut buf,
            &Array::Float(Values::from(&[8.0, 13.0][..])),
            b"f,8,13",
        )?;

        buf.clear();
        let array = Array::Float(Values::from(&[f32::NAN][..]));
        assert!(matches!(
            write_array(&mut buf, &array),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }
}
