use std::{
    borrow::Cow,
    io::{self, Write},
};

use noodles_vcf::variant::record::info::field::{self, value::array::Values};

use crate::record::codec::{
    Value,
    encoder::value::{self, write_type},
    value::{Float, Int8, Int16, Int32, Type},
};

const MISSING_VALUE: char = '.';
const DELIMITER: char = ',';

pub(super) fn write_value<W>(writer: &mut W, value: Option<field::Value<'_>>) -> io::Result<()>
where
    W: Write,
{
    match value {
        Some(field::Value::Integer(n)) => write_integer_value(writer, n),
        Some(field::Value::Float(n)) => write_float_value(writer, n),
        Some(field::Value::Flag) => write_flag_value(writer),
        Some(field::Value::Character(c)) => write_character_value(writer, c),
        Some(field::Value::String(s)) => write_string_value(writer, &s),
        Some(field::Value::Array(field::value::Array::Integer(values))) => {
            write_integer_array_value(writer, values)
        }
        Some(field::Value::Array(field::value::Array::Float(values))) => {
            write_float_array_value(writer, values)
        }
        Some(field::Value::Array(field::value::Array::Character(values))) => {
            write_character_array_value(writer, values)
        }
        Some(field::Value::Array(field::value::Array::String(values))) => {
            write_string_array_value(writer, values)
        }
        None => write_missing_value(writer),
    }
}

fn write_integer_value<W>(writer: &mut W, n: i32) -> io::Result<()>
where
    W: Write,
{
    if n >= 0 {
        if n <= i32::from(Int8::MAX_VALUE) {
            value::write_value(writer, Some(Value::Int8(Some(Int8::Value(n as i8)))))
        } else if n <= i32::from(Int16::MAX_VALUE) {
            value::write_value(writer, Some(Value::Int16(Some(Int16::Value(n as i16)))))
        } else {
            value::write_value(writer, Some(Value::Int32(Some(Int32::Value(n)))))
        }
    } else if n >= i32::from(Int8::MIN_VALUE) {
        value::write_value(writer, Some(Value::Int8(Some(Int8::Value(n as i8)))))
    } else if n >= i32::from(Int16::MIN_VALUE) {
        value::write_value(writer, Some(Value::Int16(Some(Int16::Value(n as i16)))))
    } else if n >= Int32::MIN_VALUE {
        value::write_value(writer, Some(Value::Int32(Some(Int32::Value(n)))))
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid info field integer value: {n}"),
        ))
    }
}

fn write_float_value<W>(writer: &mut W, n: f32) -> io::Result<()>
where
    W: Write,
{
    match Float::from(n) {
        Float::Value(n) => value::write_value(writer, Some(Value::Float(Some(Float::Value(n))))),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid info field float value: {n}"),
        )),
    }
}

fn write_flag_value<W>(writer: &mut W) -> io::Result<()>
where
    W: Write,
{
    value::write_value(writer, None)
}

fn write_character_value<W>(writer: &mut W, c: char) -> io::Result<()>
where
    W: Write,
{
    if c == '\0' {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid info field character value: {c:?}"),
        ));
    }

    let s = c.to_string();
    value::write_value(writer, Some(Value::String(Some(&s))))
}

fn write_string_value<W>(writer: &mut W, s: &str) -> io::Result<()>
where
    W: Write,
{
    if s.is_empty() || s.contains('\0') {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid info field string value: {s:?}"),
        ));
    }

    value::write_value(writer, Some(Value::String(Some(s))))
}

fn write_integer_array_value<W>(
    writer: &mut W,
    values: Box<dyn Values<'_, i32> + '_>,
) -> io::Result<()>
where
    W: Write,
{
    write_integer_array_items(writer, values.iter(), &mut Vec::new())
}

/// Scratch for the raw INFO array writers, kept across fields.
#[derive(Default)]
pub(crate) struct ArrayBufs {
    pub(super) integers: Vec<Option<i32>>,
    pub(super) floats: Vec<f32>,
}

/// Splits a raw array as `<&str as Values<_>>::iter` does: `.` is missing, an empty item an error.
fn raw_items<T>(src: &str) -> impl Iterator<Item = io::Result<Option<T>>> + '_
where
    T: std::str::FromStr,
    T::Err: Into<Box<dyn std::error::Error + Send + Sync>>,
{
    src.split(DELIMITER).map(|s| match s {
        "." => Ok(None),
        "" => Err(io::Error::new(io::ErrorKind::InvalidData, "empty value")),
        _ => s
            .parse()
            .map(Some)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)),
    })
}

pub(super) fn write_raw_integer_array_value<W>(
    writer: &mut W,
    src: &str,
    vs: &mut Vec<Option<i32>>,
) -> io::Result<()>
where
    W: Write,
{
    write_integer_array_items(writer, raw_items(src), vs)
}

fn write_integer_array_items<W, I>(
    writer: &mut W,
    values: I,
    vs: &mut Vec<Option<i32>>,
) -> io::Result<()>
where
    W: Write,
    I: Iterator<Item = io::Result<Option<i32>>>,
{
    vs.clear();
    let (mut min, mut max) = (i32::MAX, i32::MIN);

    for result in values {
        let value = result?;

        if let Some(n) = value {
            if n < Int32::MIN_VALUE {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid info field integer array value: {n}"),
                ));
            }

            min = min.min(n);
            max = max.max(n);
        }

        vs.push(value);
    }

    if vs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "info field integer array cannot be empty",
        ));
    }

    if min >= i32::from(Int8::MIN_VALUE) && max <= i32::from(Int8::MAX_VALUE) {
        write_int8_array_value(writer, vs)
    } else if min >= i32::from(Int16::MIN_VALUE) && max <= i32::from(Int16::MAX_VALUE) {
        write_int16_array_value(writer, vs)
    } else {
        write_int32_array_value(writer, vs)
    }
}

fn write_int8_array_value<W>(writer: &mut W, values: &[Option<i32>]) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int8(values.len())))?;

    write_le_values(writer, values, |value| match value {
        Some(n) => (n as i8).to_le_bytes(),
        None => i8::from(Int8::Missing).to_le_bytes(),
    })
}

fn write_int16_array_value<W>(writer: &mut W, values: &[Option<i32>]) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int16(values.len())))?;

    write_le_values(writer, values, |value| match value {
        Some(n) => (n as i16).to_le_bytes(),
        None => i16::from(Int16::Missing).to_le_bytes(),
    })
}

fn write_int32_array_value<W>(writer: &mut W, values: &[Option<i32>]) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int32(values.len())))?;

    write_le_values(writer, values, |value| match value {
        Some(n) => n.to_le_bytes(),
        None => i32::from(Int32::Missing).to_le_bytes(),
    })
}

/// Writes each value's `N` little-endian bytes, filling a stack buffer and writing it once per
/// chunk instead of once per value.
fn write_le_values<W, T, const N: usize>(
    writer: &mut W,
    values: &[T],
    encode: impl Fn(T) -> [u8; N],
) -> io::Result<()>
where
    W: Write,
    T: Copy,
{
    let mut buf = [0; 64];

    for chunk in values.chunks(buf.len() / N) {
        let (cells, _) = buf.as_chunks_mut::<N>();

        for (cell, &v) in cells.iter_mut().zip(chunk) {
            *cell = encode(v);
        }

        writer.write_all(&buf[..chunk.len() * N])?;
    }

    Ok(())
}

fn write_float_array_value<W>(
    writer: &mut W,
    values: Box<dyn Values<'_, f32> + '_>,
) -> io::Result<()>
where
    W: Write,
{
    write_float_array_items(writer, values.iter(), &mut Vec::new())
}

pub(super) fn write_raw_float_array_value<W>(
    writer: &mut W,
    src: &str,
    vs: &mut Vec<f32>,
) -> io::Result<()>
where
    W: Write,
{
    write_float_array_items(writer, raw_items(src), vs)
}

fn write_float_array_items<W, I>(writer: &mut W, values: I, vs: &mut Vec<f32>) -> io::Result<()>
where
    W: Write,
    I: Iterator<Item = io::Result<Option<f32>>>,
{
    vs.clear();

    for result in values {
        let n = match result? {
            Some(n) => match Float::from(n) {
                Float::Value(n) => n,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid info field float array value: {n}"),
                    ));
                }
            },
            None => f32::from(Float::Missing),
        };

        vs.push(n);
    }

    if vs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "info field float array cannot be empty",
        ));
    }

    write_type(writer, Some(Type::Float(vs.len())))?;
    write_le_values(writer, vs, f32::to_le_bytes)
}

fn write_character_array_value<W>(
    writer: &mut W,
    values: Box<dyn Values<'_, char> + '_>,
) -> io::Result<()>
where
    W: Write,
{
    if values.len() == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "info field character array cannot be empty",
        ));
    }

    let mut s = String::new();

    for (i, result) in values.iter().enumerate() {
        if i > 0 {
            s.push(DELIMITER);
        }

        match result? {
            Some(c) => {
                if matches!(c, MISSING_VALUE | DELIMITER | '\0') {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid info field character array value: {c:?}"),
                    ));
                }

                s.push(c);
            }
            None => s.push(MISSING_VALUE),
        }
    }

    value::write_value(writer, Some(Value::String(Some(&s))))
}

fn write_string_array_value<W>(
    writer: &mut W,
    values: Box<dyn Values<'_, Cow<'_, str>> + '_>,
) -> io::Result<()>
where
    W: Write,
{
    if values.len() == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "info field string array cannot be empty",
        ));
    }

    let mut s = String::new();

    for (i, result) in values.iter().enumerate() {
        if i > 0 {
            s.push(DELIMITER);
        }

        match result? {
            Some(t) => {
                if t.is_empty() || t == "." || t.contains([DELIMITER, '\0']) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid info field string array value: {t:?}"),
                    ));
                }

                s.push_str(&t);
            }
            None => s.push(MISSING_VALUE),
        }
    }

    value::write_value(writer, Some(Value::String(Some(&s))))
}

fn write_missing_value<W>(writer: &mut W) -> io::Result<()>
where
    W: Write,
{
    value::write_value(writer, None)
}

#[cfg(test)]
mod tests {
    use noodles_vcf::variant::record_buf::info::field::Value as ValueBuf;

    use super::*;

    #[test]
    fn test_write_value_with_integer_value() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, value: &ValueBuf, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_value(buf, Some(value.into()))?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let value = ValueBuf::from(-2147483641);
        buf.clear();
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(ref e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        let value = ValueBuf::from(-2147483640);
        t(&mut buf, &value, &[0x13, 0x08, 0x00, 0x00, 0x80])?;

        let value = ValueBuf::from(-32761);
        t(&mut buf, &value, &[0x13, 0x07, 0x80, 0xff, 0xff])?;

        let value = ValueBuf::from(-32760);
        t(&mut buf, &value, &[0x12, 0x08, 0x80])?;

        let value = ValueBuf::from(-121);
        t(&mut buf, &value, &[0x12, 0x87, 0xff])?;

        let value = ValueBuf::from(-120);
        t(&mut buf, &value, &[0x11, 0x88])?;

        let value = ValueBuf::from(0);
        t(&mut buf, &value, &[0x11, 0x00])?;

        let value = ValueBuf::from(127);
        t(&mut buf, &value, &[0x11, 0x7f])?;

        let value = ValueBuf::from(128);
        t(&mut buf, &value, &[0x12, 0x80, 0x00])?;

        let value = ValueBuf::from(32767);
        t(&mut buf, &value, &[0x12, 0xff, 0x7f])?;

        let value = ValueBuf::from(32768);
        t(&mut buf, &value, &[0x13, 0x00, 0x80, 0x00, 0x00])?;

        let value = ValueBuf::from(2147483647);
        t(&mut buf, &value, &[0x13, 0xff, 0xff, 0xff, 0x7f])?;

        Ok(())
    }

    #[test]
    fn test_write_value_with_float_value() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        let value = ValueBuf::from(0.0);
        write_value(&mut buf, Some((&value).into()))?;
        let expected = [0x15, 0x00, 0x00, 0x00, 0x00];
        assert_eq!(buf, expected);

        buf.clear();
        let value = ValueBuf::from(f32::from(Float::Missing));
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_value_with_flag_value() -> io::Result<()> {
        let mut buf = Vec::new();
        let value = ValueBuf::Flag;
        write_value(&mut buf, Some((&value).into()))?;

        let expected = [0x00];

        assert_eq!(buf, expected);

        Ok(())
    }

    #[test]
    fn test_write_value_with_character_value() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        let value = ValueBuf::Character('n');
        write_value(&mut buf, Some((&value).into()))?;
        let expected = [0x17, 0x6e];
        assert_eq!(buf, expected);

        buf.clear();
        let value = ValueBuf::Character('\0');
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_value_with_string_value() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        let value = ValueBuf::String(String::from("ndls"));
        write_value(&mut buf, Some((&value).into()))?;
        let expected = [0x47, 0x6e, 0x64, 0x6c, 0x73];
        assert_eq!(buf, expected);

        for s in ["", "n\0d"] {
            buf.clear();
            let value = ValueBuf::String(String::from(s));
            assert!(matches!(
                write_value(&mut buf, Some((&value).into())),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_value_with_integer_array_value() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, value: Option<ValueBuf>, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_value(buf, value.as_ref().map(|v| v.into()))?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let value = ValueBuf::from(vec![Some(-2147483641), Some(-2147483640)]);
        buf.clear();
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(ref e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        let value = ValueBuf::from(vec![Some(-2147483640), Some(-2147483639)]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0x08, 0x00, 0x00, 0x80, 0x09, 0x00, 0x00, 0x80],
        )?;
        let value = ValueBuf::from(vec![Some(-2147483640), None]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0x08, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80],
        )?;

        let value = ValueBuf::from(vec![Some(-32761), Some(-32760)]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0x07, 0x80, 0xff, 0xff, 0x08, 0x80, 0xff, 0xff],
        )?;
        let value = ValueBuf::from(vec![Some(-32761), None]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0x07, 0x80, 0xff, 0xff, 0x00, 0x00, 0x00, 0x80],
        )?;

        let value = ValueBuf::from(vec![Some(-32760), Some(-32759)]);
        t(&mut buf, Some(value), &[0x22, 0x08, 0x80, 0x09, 0x80])?;
        let value = ValueBuf::from(vec![Some(-32760), None]);
        t(&mut buf, Some(value), &[0x22, 0x08, 0x80, 0x00, 0x80])?;

        let value = ValueBuf::from(vec![Some(-121), Some(-120)]);
        t(&mut buf, Some(value), &[0x22, 0x87, 0xff, 0x88, 0xff])?;
        let value = ValueBuf::from(vec![Some(-121), None]);
        t(&mut buf, Some(value), &[0x22, 0x87, 0xff, 0x00, 0x80])?;

        let value = ValueBuf::from(vec![Some(-120), Some(-119)]);
        t(&mut buf, Some(value), &[0x21, 0x88, 0x89])?;
        let value = ValueBuf::from(vec![Some(-120), None]);
        t(&mut buf, Some(value), &[0x21, 0x88, 0x80])?;

        let value = ValueBuf::from(vec![None, Some(0), Some(1)]);
        t(&mut buf, Some(value), &[0x31, 0x80, 0x00, 0x01])?;
        let value = ValueBuf::from(vec![Some(-1), Some(0), Some(1)]);
        t(&mut buf, Some(value), &[0x31, 0xff, 0x00, 0x01])?;
        let value = ValueBuf::from(vec![Some(-1), Some(0), None]);
        t(&mut buf, Some(value), &[0x31, 0xff, 0x00, 0x80])?;

        let value = ValueBuf::from(vec![Some(126), Some(127)]);
        t(&mut buf, Some(value), &[0x21, 0x7e, 0x7f])?;
        let value = ValueBuf::from(vec![None, Some(127)]);
        t(&mut buf, Some(value), &[0x21, 0x80, 0x7f])?;

        let value = ValueBuf::from(vec![Some(127), Some(128)]);
        t(&mut buf, Some(value), &[0x22, 0x7f, 0x00, 0x80, 0x00])?;
        let value = ValueBuf::from(vec![None, Some(128)]);
        t(&mut buf, Some(value), &[0x22, 0x00, 0x80, 0x80, 0x00])?;

        let value = ValueBuf::from(vec![Some(32766), Some(32767)]);
        t(&mut buf, Some(value), &[0x22, 0xfe, 0x7f, 0xff, 0x7f])?;
        let value = ValueBuf::from(vec![None, Some(32767)]);
        t(&mut buf, Some(value), &[0x22, 0x00, 0x80, 0xff, 0x7f])?;

        let value = ValueBuf::from(vec![Some(32767), Some(32768)]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0xff, 0x7f, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00],
        )?;
        let value = ValueBuf::from(vec![None, Some(32768)]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0x00, 0x00, 0x00, 0x80, 0x00, 0x80, 0x00, 0x00],
        )?;

        let value = ValueBuf::from(vec![Some(2147483646), Some(2147483647)]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0xfe, 0xff, 0xff, 0x7f, 0xff, 0xff, 0xff, 0x7f],
        )?;
        let value = ValueBuf::from(vec![None, Some(2147483647)]);
        t(
            &mut buf,
            Some(value),
            &[0x23, 0x00, 0x00, 0x00, 0x80, 0xff, 0xff, 0xff, 0x7f],
        )?;

        buf.clear();
        let value = ValueBuf::from(Vec::<Option<i32>>::new());
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_value_with_float_array_value() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, value: Option<ValueBuf>, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_value(buf, value.as_ref().map(|v| v.into()))?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let value = ValueBuf::from(vec![Some(0.0), Some(1.0)]);
        t(
            &mut buf,
            Some(value),
            &[0x25, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80, 0x3f],
        )?;

        let value = ValueBuf::from(vec![Some(0.0), None]);
        t(
            &mut buf,
            Some(value),
            &[0x25, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x80, 0x7f],
        )?;

        buf.clear();
        let value = ValueBuf::from(Vec::<Option<f32>>::new());
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_value_with_character_array_value() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, value: Option<ValueBuf>, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_value(buf, value.as_ref().map(|v| v.into()))?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let value = ValueBuf::from(vec![Some('n'), Some('d'), Some('l'), Some('s')]);
        t(
            &mut buf,
            Some(value),
            &[0x77, 0x6e, 0x2c, 0x64, 0x2c, 0x6c, 0x2c, 0x73],
        )?;

        let value = ValueBuf::from(vec![Some('n'), Some('d'), Some('l'), None]);
        t(
            &mut buf,
            Some(value),
            &[0x77, 0x6e, 0x2c, 0x64, 0x2c, 0x6c, 0x2c, 0x2e],
        )?;

        buf.clear();
        let value = ValueBuf::from(Vec::<Option<char>>::new());
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        for c in ['.', ',', '\0'] {
            buf.clear();
            let value = ValueBuf::from(vec![Some(c)]);
            assert!(matches!(
                write_value(&mut buf, Some((&value).into())),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_value_with_string_array_value() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, value: Option<ValueBuf>, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_value(buf, value.as_ref().map(|v| v.into()))?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        let value = ValueBuf::from(vec![Some(String::from("nd")), Some(String::from("ls"))]);
        t(&mut buf, Some(value), &[0x57, 0x6e, 0x64, 0x2c, 0x6c, 0x73])?;

        let value = ValueBuf::from(vec![Some(String::from("nd")), None]);
        t(&mut buf, Some(value), &[0x47, 0x6e, 0x64, 0x2c, 0x2e])?;

        buf.clear();
        let value = ValueBuf::from(Vec::<Option<String>>::new());
        assert!(matches!(
            write_value(&mut buf, Some((&value).into())),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        for s in ["", ".", "n,d", "n\0d"] {
            buf.clear();
            let value = ValueBuf::from(vec![Some(String::from(s))]);
            assert!(matches!(
                write_value(&mut buf, Some((&value).into())),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_value_with_missing_value() -> io::Result<()> {
        let mut buf = Vec::new();
        write_value(&mut buf, None)?;
        assert_eq!(buf, [0x00]);
        Ok(())
    }
}
