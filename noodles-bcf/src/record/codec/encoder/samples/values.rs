use std::io::{self, Write};

use noodles_vcf::{
    header::record::value::{Map, map::Format},
    variant::record::samples::series::{
        Value,
        value::Array,
        value::{Genotype, genotype::Phasing},
    },
};

use crate::{
    io::writer::num::{write_f32_le, write_i8, write_i16_le, write_i32_le},
    record::codec::{
        encoder::value::write_type,
        value::{Float, Int8, Int16, Int32, Type},
    },
};

const DELIMITER: char = ',';
const MISSING: char = '.';
const NUL: u8 = 0x00;
const MISSING_ALLELE: i32 = 0;

pub(super) fn write_values(
    writer: &mut Vec<u8>,
    format: &Map<Format>,
    values: &[Option<Value<'_>>],
) -> io::Result<()> {
    use noodles_vcf::header::record::value::map::format::{self, Number};

    match format.ty() {
        format::Type::Integer => match format.number() {
            Number::Count(1) => write_integer_values(writer, values),
            _ => write_integer_array_values(writer, values),
        },
        format::Type::Float => match format.number() {
            Number::Count(1) => write_float_values(writer, values),
            _ => write_float_array_values(writer, values),
        },
        format::Type::Character => match format.number() {
            Number::Count(1) => write_character_values(writer, values),
            _ => write_character_array_values(writer, values),
        },
        format::Type::String => match format.number() {
            Number::Count(1) => write_string_values(writer, values),
            _ => write_string_array_values(writer, values),
        },
    }
}

fn write_integer_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    let (mut min, mut max) = (i32::MAX, i32::MIN);

    for value in values {
        let n = match value {
            Some(Value::Integer(n)) => *n,
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Integer, got {v:?}"),
                ));
            }
            None => 0,
        };

        min = min.min(n);
        max = max.max(n);
    }

    if min >= i32::from(Int8::MIN_VALUE) {
        if max <= i32::from(Int8::MAX_VALUE) {
            write_int8_values(writer, values)
        } else if max <= i32::from(Int16::MAX_VALUE) {
            write_int16_values(writer, values)
        } else {
            write_int32_values(writer, values)
        }
    } else if min >= i32::from(Int16::MIN_VALUE) {
        if max <= i32::from(Int16::MAX_VALUE) {
            write_int16_values(writer, values)
        } else {
            write_int32_values(writer, values)
        }
    } else if min >= Int32::MIN_VALUE {
        write_int32_values(writer, values)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid samples field integer value: {min}"),
        ))
    }
}

fn write_int8_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    write_type(writer, Some(Type::Int8(1)))?;

    for value in values {
        match value {
            Some(Value::Integer(n)) => {
                let m =
                    i8::try_from(*n).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
                write_i8(writer, m)?;
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Integer, got {v:?}"),
                ));
            }
            None => write_i8(writer, i8::from(Int8::Missing))?,
        }
    }

    Ok(())
}

fn write_int16_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    write_type(writer, Some(Type::Int16(1)))?;

    for value in values {
        match value {
            Some(Value::Integer(n)) => {
                let m = i16::try_from(*n)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
                write_i16_le(writer, m)?;
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Integer, got {v:?}"),
                ));
            }
            None => write_i16_le(writer, i16::from(Int16::Missing))?,
        }
    }

    Ok(())
}

fn write_int32_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    write_type(writer, Some(Type::Int32(1)))?;

    for value in values {
        match value {
            Some(Value::Integer(n)) => write_i32_le(writer, *n)?,
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Integer, got {v:?}"),
                ));
            }
            None => write_i32_le(writer, i32::from(Int32::Missing))?,
        }
    }

    Ok(())
}

fn write_integer_array_values(
    writer: &mut Vec<u8>,
    values: &[Option<Value<'_>>],
) -> io::Result<()> {
    // Parse each sample's array once; a missing sample is one missing value.
    let mut buf: Vec<Option<i32>> = Vec::with_capacity(values.len());
    let mut lens: Vec<usize> = Vec::with_capacity(values.len());
    let (mut min, mut max) = (i32::MAX, i32::MIN);

    for value in values {
        match value {
            Some(Value::Array(Array::Integer(vs))) => {
                let start = buf.len();

                for result in vs.iter() {
                    let v = result?;
                    let n = v.unwrap_or_default();
                    min = min.min(n);
                    max = max.max(n);
                    buf.push(v);
                }

                let len = buf.len() - start;

                if len == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "samples field integer array cannot be empty",
                    ));
                }

                lens.push(len);
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Integer), got {v:?}"),
                ));
            }
            None => {
                buf.push(None);
                lens.push(1);
            }
        }
    }

    write_integer_array_buf(writer, &buf, &lens, min, max)
}

/// Writes integer arrays given as unparsed VCF text, `None` being a missing sample value; each
/// field gets `check_raw_field` (`no_values` for a `Number=0` array) as it is written.
pub(super) fn write_raw_integer_array_values(
    writer: &mut Vec<u8>,
    fields: &[Option<&str>],
    no_values: bool,
    buf: &mut Vec<Option<i32>>,
    lens: &mut Vec<usize>,
) -> io::Result<()> {
    const MISSING: &str = ".";

    buf.clear();
    lens.clear();
    let (mut min, mut max) = (i32::MAX, i32::MIN);

    for (j, &field) in fields.iter().enumerate() {
        match check_raw_field(field, no_values)? {
            // Parsed as `<&str as Values<i32>>::iter` does; a field is never empty here.
            Some(src) => {
                let start = buf.len();

                for s in src.split(DELIMITER) {
                    let v = match s {
                        MISSING => None,
                        "" => {
                            let e = io::Error::new(io::ErrorKind::InvalidData, "empty value");
                            return Err(first_check_error(&fields[j + 1..], no_values, e));
                        }
                        _ => Some(s.parse().map_err(|e| {
                            let e = io::Error::new(io::ErrorKind::InvalidData, e);
                            first_check_error(&fields[j + 1..], no_values, e)
                        })?),
                    };

                    let n = v.unwrap_or_default();
                    min = min.min(n);
                    max = max.max(n);
                    buf.push(v);
                }

                lens.push(buf.len() - start);
            }
            None => {
                buf.push(None);
                lens.push(1);
            }
        }
    }

    write_integer_array_buf(writer, buf, lens, min, max)
}

/// The checks `parse_value_as` makes on a field before it would box a genotype or an array: `.`
/// is missing, empty is an error, and with `no_values` (a `Number=0` array) so is any value.
fn check_raw_field(field: Option<&str>, no_values: bool) -> io::Result<Option<&str>> {
    match field {
        None | Some(".") => Ok(None),
        Some("") => Err(io::Error::new(io::ErrorKind::InvalidData, "empty value")),
        Some(_) if no_values => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid number for type",
        )),
        field => Ok(field),
    }
}

/// The error to raise for `err`, a write error ahead of the fields `rest`: the first
/// `check_raw_field` error in `rest` if any, as when every field was checked before writing.
fn first_check_error(rest: &[Option<&str>], no_values: bool, err: io::Error) -> io::Error {
    rest.iter()
        .find_map(|&field| check_raw_field(field, no_values).err())
        .unwrap_or(err)
}

/// Writes `Number=1` integers given as unparsed VCF text, as `parse_value_as` and
/// `write_integer_values` would.
pub(super) fn write_raw_integer_values(
    writer: &mut Vec<u8>,
    fields: &[Option<&str>],
    buf: &mut Vec<Option<i32>>,
) -> io::Result<()> {
    buf.clear();
    let (mut min, mut max) = (i32::MAX, i32::MIN);

    for field in fields {
        let v = match field.map(parse_raw_scalar).transpose()?.flatten() {
            Some(s) => Some(
                s.parse()
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?,
            ),
            None => None,
        };

        let n = v.unwrap_or_default();
        min = min.min(n);
        max = max.max(n);
        buf.push(v);
    }

    if min < Int32::MIN_VALUE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid samples field integer value: {min}"),
        ));
    }

    if buf.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "missing integer array values",
        ));
    }

    // One value per sample, so no end-of-vector padding: the width write_integer_array_buf picks.
    if min >= i32::from(Int8::MIN_VALUE) && max <= i32::from(Int8::MAX_VALUE) {
        write_type(writer, Some(Type::Int8(1)))?;
        write_scalars(writer, buf, |v| {
            v.map_or(i8::from(Int8::Missing), |n| n as i8).to_le_bytes()
        });
    } else if min >= i32::from(Int16::MIN_VALUE) && max <= i32::from(Int16::MAX_VALUE) {
        write_type(writer, Some(Type::Int16(1)))?;
        write_scalars(writer, buf, |v| {
            v.map_or(i16::from(Int16::Missing), |n| n as i16)
                .to_le_bytes()
        });
    } else {
        write_type(writer, Some(Type::Int32(1)))?;
        write_scalars(writer, buf, |v| {
            v.unwrap_or(i32::from(Int32::Missing)).to_le_bytes()
        });
    }

    Ok(())
}

/// Appends each value of `src` as its `N` bytes, sizing `dst` once.
fn write_scalars<T: Copy, const N: usize>(
    dst: &mut Vec<u8>,
    src: &[T],
    encode: impl Fn(T) -> [u8; N],
) {
    let start = dst.len();
    dst.resize(start + src.len() * N, 0);

    let (cells, _) = dst[start..].as_chunks_mut::<N>();

    for (cell, &v) in cells.iter_mut().zip(src) {
        *cell = encode(v);
    }
}

/// Writes `Number=1` floats given as unparsed VCF text, as `parse_value_as` and
/// `write_float_values` would.
pub(super) fn write_raw_float_values(
    writer: &mut Vec<u8>,
    fields: &[Option<&str>],
    buf: &mut Vec<Option<f32>>,
) -> io::Result<()> {
    buf.clear();

    for field in fields {
        let v = match field.map(parse_raw_scalar).transpose()?.flatten() {
            Some(s) => Some(
                s.parse()
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?,
            ),
            None => None,
        };

        buf.push(v);
    }

    write_type(writer, Some(Type::Float(1)))?;

    for &v in buf.iter() {
        match v {
            Some(n) => match Float::from(n) {
                Float::Value(m) => write_f32_le(writer, m)?,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid samples field float value: {n}"),
                    ));
                }
            },
            None => write_f32_le(writer, f32::from(Float::Missing))?,
        }
    }

    Ok(())
}

/// The checks `parse_value_as` makes on a field before parsing it: empty is an error, `.` missing.
fn parse_raw_scalar(src: &str) -> io::Result<Option<&str>> {
    match src {
        "" => Err(io::Error::new(io::ErrorKind::InvalidData, "empty value")),
        "." => Ok(None),
        _ => Ok(Some(src)),
    }
}

fn write_integer_array_buf(
    writer: &mut Vec<u8>,
    buf: &[Option<i32>],
    lens: &[usize],
    min: i32,
    max: i32,
) -> io::Result<()> {
    let max_len = lens.iter().copied().max().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "missing integer array values")
    })?;

    if min >= i32::from(Int8::MIN_VALUE) {
        if max <= i32::from(Int8::MAX_VALUE) {
            write_int8_array_values(writer, buf, lens, max_len)
        } else if max <= i32::from(Int16::MAX_VALUE) {
            write_int16_array_values(writer, buf, lens, max_len)
        } else {
            write_int32_array_values(writer, buf, lens, max_len)
        }
    } else if min >= i32::from(Int16::MIN_VALUE) {
        if max <= i32::from(Int16::MAX_VALUE) {
            write_int16_array_values(writer, buf, lens, max_len)
        } else {
            write_int32_array_values(writer, buf, lens, max_len)
        }
    } else if min >= Int32::MIN_VALUE {
        write_int32_array_values(writer, buf, lens, max_len)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid samples field integer array value: {min}"),
        ))
    }
}

fn write_int8_array_values(
    writer: &mut Vec<u8>,
    buf: &[Option<i32>],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::Int8(max_len)))?;

    // min/max chose the width, so every value fits it.
    write_padded(
        writer,
        buf,
        lens,
        max_len,
        |v| v.map_or(i8::from(Int8::Missing), |n| n as i8).to_le_bytes(),
        i8::from(Int8::EndOfVector).to_le_bytes(),
    );

    Ok(())
}

fn write_int16_array_values(
    writer: &mut Vec<u8>,
    buf: &[Option<i32>],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::Int16(max_len)))?;

    // min/max chose the width, so every value fits it.
    write_padded(
        writer,
        buf,
        lens,
        max_len,
        |v| {
            v.map_or(i16::from(Int16::Missing), |n| n as i16)
                .to_le_bytes()
        },
        i16::from(Int16::EndOfVector).to_le_bytes(),
    );

    Ok(())
}

fn write_int32_array_values(
    writer: &mut Vec<u8>,
    buf: &[Option<i32>],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::Int32(max_len)))?;

    // min/max chose the width, so every value fits it.
    write_padded(
        writer,
        buf,
        lens,
        max_len,
        |v| v.unwrap_or(i32::from(Int32::Missing)).to_le_bytes(),
        i32::from(Int32::EndOfVector).to_le_bytes(),
    );

    Ok(())
}

fn write_float_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    write_type(writer, Some(Type::Float(1)))?;

    for value in values {
        match value {
            Some(Value::Float(n)) => match Float::from(*n) {
                Float::Value(m) => write_f32_le(writer, m)?,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid samples field float value: {n}"),
                    ));
                }
            },
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Float, got {v:?}"),
                ));
            }
            None => write_f32_le(writer, f32::from(Float::Missing))?,
        }
    }

    Ok(())
}

fn write_float_array_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    let mut max_len: Option<usize> = None;

    for value in values {
        match value {
            Some(Value::Array(Array::Float(vs))) => {
                if vs.len() == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "samples field float array cannot be empty",
                    ));
                }

                max_len = Some(max_len.unwrap_or_default().max(vs.len()));
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Float), got {v:?}"),
                ));
            }
            None => {
                max_len = Some(max_len.unwrap_or_default().max(1));
            }
        }
    }

    let max_len = max_len
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing float array values"))?;

    write_type(writer, Some(Type::Float(max_len)))?;

    for value in values {
        let len = match value {
            Some(Value::Array(Array::Float(vs))) => {
                for result in vs.iter() {
                    let v = result?;

                    let raw_value = match v {
                        Some(n) => match Float::from(n) {
                            Float::Value(m) => m,
                            _ => {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    format!("invalid samples field float array value: {n}"),
                                ));
                            }
                        },
                        None => f32::from(Float::Missing),
                    };

                    write_f32_le(writer, raw_value)?;
                }

                vs.len()
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Float), got {v:?}"),
                ));
            }
            None => {
                write_f32_le(writer, f32::from(Float::Missing))?;
                1
            }
        };

        if len < max_len {
            for _ in 0..(max_len - len) {
                write_f32_le(writer, f32::from(Float::EndOfVector))?;
            }
        }
    }

    Ok(())
}

fn write_character_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    // TODO: Use `char::MAX_LEN_UTF8` when MSRV >= 1.93.0.
    const MAX_LEN_UTF8: usize = 4;

    let mut max_len: Option<usize> = None;

    for value in values {
        let len = match value {
            Some(Value::Character(c)) => {
                if matches!(*c, MISSING | '\0') {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid samples field character value: {c:?}"),
                    ));
                }

                c.len_utf8()
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Character, got {v:?}"),
                ));
            }
            None => 1,
        };

        max_len = Some(max_len.unwrap_or_default().max(len));
    }

    let max_len = max_len
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing character values"))?;

    write_type(writer, Some(Type::String(max_len)))?;

    for value in values {
        let mut dst = [NUL; MAX_LEN_UTF8];

        match value {
            Some(Value::Character(c)) => {
                c.encode_utf8(&mut dst);
            }
            None => dst[0] = b'.',
            Some(_) => unreachable!(),
        }

        writer.write_all(&dst[..max_len])?;
    }

    Ok(())
}

fn write_character_array_values(
    writer: &mut Vec<u8>,
    values: &[Option<Value<'_>>],
) -> io::Result<()> {
    let mut buf = String::with_capacity(values.len());
    let mut lens = Vec::with_capacity(values.len());
    let mut max_len: Option<usize> = None;

    for value in values {
        let start = buf.len();

        match value {
            Some(Value::Array(Array::Character(cs))) => {
                if cs.len() == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "samples field character array cannot be empty",
                    ));
                }

                for (i, result) in cs.iter().enumerate() {
                    if i > 0 {
                        buf.push(DELIMITER);
                    }

                    match result? {
                        Some(c) => {
                            if matches!(c, MISSING | DELIMITER | '\0') {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    format!("invalid samples field character array value: {c:?}"),
                                ));
                            }

                            buf.push(c);
                        }
                        None => buf.push(MISSING),
                    }
                }
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Character), got {v:?}"),
                ));
            }
            None => buf.push(MISSING),
        }

        let len = buf.len() - start;
        lens.push(len);

        max_len = Some(max_len.unwrap_or_default().max(len));
    }

    let max_len = max_len.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "missing character array values",
        )
    })?;

    write_padded_string_values(writer, buf.as_bytes(), &lens, max_len)
}

fn write_string_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    let mut max_len: Option<usize> = None;

    for value in values {
        let len = match value {
            Some(Value::String(s)) => {
                if s.is_empty() || s == "." || s.contains('\0') {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid samples field string value: {s:?}"),
                    ));
                }

                s.len()
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected String, got {v:?}"),
                ));
            }
            None => 1,
        };

        max_len = Some(max_len.unwrap_or_default().max(len));
    }

    let max_len = max_len
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing string values"))?;

    write_type(writer, Some(Type::String(max_len)))?;

    for value in values {
        match value {
            Some(Value::String(s)) => {
                writer.write_all(s.as_bytes())?;
                write_nul_padding(writer, max_len - s.len())?;
            }
            None => {
                writer.write_all(b".")?;
                write_nul_padding(writer, max_len - 1)?;
            }
            Some(_) => unreachable!(),
        }
    }

    Ok(())
}

/// Writes `Number=1` strings given as unparsed VCF text with no `%` (so percent decoding would
/// return them unchanged), as `parse_value_as` and `write_string_values` would.
pub(super) fn write_raw_string_values(
    writer: &mut Vec<u8>,
    fields: &[Option<&str>],
) -> io::Result<()> {
    // `parse_value_as` checks every field before `write_string_values` checks any.
    for field in fields.iter().flatten() {
        parse_raw_scalar(field)?;
    }

    let mut max_len: Option<usize> = None;

    for field in fields {
        let len = match field {
            Some(".") | None => 1,
            Some(s) => {
                if s.contains('\0') {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid samples field string value: {s:?}"),
                    ));
                }

                s.len()
            }
        };

        max_len = Some(max_len.unwrap_or_default().max(len));
    }

    let max_len = max_len
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing string values"))?;

    write_type(writer, Some(Type::String(max_len)))?;

    for field in fields {
        let s = field.unwrap_or(".");
        writer.extend_from_slice(s.as_bytes());
        write_nul_padding(writer, max_len - s.len())?;
    }

    Ok(())
}

fn write_string_array_values(writer: &mut Vec<u8>, values: &[Option<Value<'_>>]) -> io::Result<()> {
    let mut buf = String::with_capacity(values.len());
    let mut lens = Vec::with_capacity(values.len());
    let mut max_len: Option<usize> = None;

    for value in values {
        let start = buf.len();

        match value {
            Some(Value::Array(Array::String(vs))) => {
                if vs.len() == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "samples field string array cannot be empty",
                    ));
                }

                for (i, result) in vs.iter().enumerate() {
                    if i > 0 {
                        buf.push(DELIMITER);
                    }

                    match result? {
                        Some(t) => {
                            if t.is_empty() || t == "." || t.contains([DELIMITER, '\0']) {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    format!("invalid samples field string array value: {t:?}"),
                                ));
                            }

                            buf.push_str(&t);
                        }
                        None => buf.push(MISSING),
                    }
                }
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::String), got {v:?}"),
                ));
            }
            None => buf.push(MISSING),
        }

        let len = buf.len() - start;
        lens.push(len);

        max_len = Some(max_len.unwrap_or_default().max(len));
    }

    let max_len = max_len.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "missing string array values")
    })?;

    write_padded_string_values(writer, buf.as_bytes(), &lens, max_len)
}

fn write_padded_string_values(
    writer: &mut Vec<u8>,
    src: &[u8],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::String(max_len)))?;

    let mut start = 0;

    for &len in lens {
        let end = start + len;
        writer.write_all(&src[start..end])?;
        write_nul_padding(writer, max_len - len)?;
        start = end;
    }

    Ok(())
}

fn write_nul_padding(writer: &mut Vec<u8>, mut len: usize) -> io::Result<()> {
    const NULS: [u8; 64] = [NUL; 64];

    while len > 0 {
        let n = len.min(NULS.len());
        writer.write_all(&NULS[..n])?;
        len -= n;
    }

    Ok(())
}

/// Appends `lens.len()` vectors of `max_len` values, each `lens[i]` values of `src` padded with
/// `eov`, sizing `dst` once and storing each value's `N` bytes in place.
fn write_padded<T: Copy, const N: usize>(
    dst: &mut Vec<u8>,
    src: &[T],
    lens: &[usize],
    max_len: usize,
    encode: impl Fn(T) -> [u8; N],
    eov: [u8; N],
) {
    if max_len == 0 {
        return; // every len is 0 too: nothing to write
    }

    let start = dst.len();
    dst.resize(start + lens.len() * max_len * N, 0);

    let (cells, _) = dst[start..].as_chunks_mut::<N>();
    let mut values = src;

    for (row, &len) in cells.chunks_exact_mut(max_len).zip(lens) {
        let (head, rest) = values.split_at(len);

        for (cell, &v) in row.iter_mut().zip(head) {
            *cell = encode(v);
        }

        row[len..].fill(eov);
        values = rest;
    }
}

pub(super) fn write_genotype_values(
    writer: &mut Vec<u8>,
    values: &[Option<Value<'_>>],
) -> io::Result<()> {
    // One flat buffer and per-sample lengths instead of a Vec<i32> per sample.
    let mut raw_values = Vec::with_capacity(values.len() * 2);
    let mut lens = Vec::with_capacity(values.len());
    let mut max_len = 0;

    for value in values {
        let start = raw_values.len();

        encode_genotype_value(value.as_ref(), &mut raw_values)?;

        let len = raw_values.len() - start;
        max_len = max_len.max(len);
        lens.push(len);
    }

    write_genotype_buf(writer, &raw_values, &lens, max_len)
}

/// Writes genotypes given as unparsed VCF text, `None` being a missing sample value. Each field
/// first gets `check_raw_field` as it is written.
pub(super) fn write_raw_genotypes(
    writer: &mut Vec<u8>,
    fields: &[Option<&str>],
    raw_values: &mut Vec<i32>,
    lens: &mut Vec<usize>,
) -> io::Result<()> {
    use noodles_vcf::{
        header::record::value::map::format::{Number, Type},
        record::samples::series::value::parse_value_as,
        variant::record::samples::keys::key,
    };

    raw_values.clear();
    lens.clear();
    let mut max_len = 0;

    for (j, &field) in fields.iter().enumerate() {
        let start = raw_values.len();

        match check_raw_field(field, false)? {
            // The common shapes, encoded as the genotype parser reads them: a lone allele is
            // phased, and both alleles of `a/b` or `a|b` take the separator's phasing.
            Some(s) => {
                let encoded = match *s.as_bytes() {
                    [a] => raw_allele(a).map(|x| raw_values.push(x | 1)),
                    [a, sep @ (b'/' | b'|'), b] => match (raw_allele(a), raw_allele(b)) {
                        (Some(x), Some(y)) => {
                            let phased = i32::from(sep == b'|');
                            raw_values.extend([x | phased, y | phased]);
                            Some(())
                        }
                        _ => None,
                    },
                    _ => None,
                };

                if encoded.is_none() {
                    // A `GT` value is parsed as a genotype whatever its definition.
                    parse_value_as(s, key::GENOTYPE, || (Number::Count(1), Type::String))
                        .and_then(|value| encode_genotype_value(value.as_ref(), raw_values))
                        .map_err(|e| first_check_error(&fields[j + 1..], false, e))?;
                }
            }
            None => raw_values.push(MISSING_ALLELE),
        }

        let len = raw_values.len() - start;
        max_len = max_len.max(len);
        lens.push(len);
    }

    write_genotype_buf(writer, raw_values, lens, max_len)
}

/// Encodes a one-character allele (`.` or a digit) without its phasing bit, as `encode_allele`.
fn raw_allele(b: u8) -> Option<i32> {
    match b {
        b'.' => Some(0),
        b'0'..=b'9' => Some((i32::from(b - b'0') + 1) << 1),
        _ => None,
    }
}

fn write_genotype_buf(
    writer: &mut Vec<u8>,
    raw_values: &[i32],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    let max = raw_values.iter().copied().fold(0, i32::max);

    if max <= i32::from(Int8::MAX_VALUE) {
        write_int8_genotype_values(writer, raw_values, lens, max_len)
    } else if max <= i32::from(Int16::MAX_VALUE) {
        write_int16_genotype_values(writer, raw_values, lens, max_len)
    } else {
        write_int32_genotype_values(writer, raw_values, lens, max_len)
    }
}

fn encode_genotype_value(value: Option<&Value<'_>>, dst: &mut Vec<i32>) -> io::Result<()> {
    match value {
        Some(Value::String(s)) => encode_genotype_str_into(s, dst),
        Some(Value::Genotype(genotype)) => encode_genotype_into(genotype.as_ref(), dst),
        None => {
            dst.push(MISSING_ALLELE);
            Ok(())
        }
        _ => Err(io::Error::from(io::ErrorKind::InvalidInput)),
    }
}

fn encode_genotype_str_into(src: &str, dst: &mut Vec<i32>) -> io::Result<()> {
    use noodles_vcf::variant::record_buf::samples::sample::value::Genotype as GenotypeBuf;

    let genotype: GenotypeBuf = src
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    encode_genotype_into(&&genotype, dst)
}

#[cfg(test)]
fn encode_genotype_str(src: &str) -> io::Result<Vec<i32>> {
    let mut dst = Vec::new();
    encode_genotype_str_into(src, &mut dst)?;
    Ok(dst)
}

#[cfg(test)]
fn encode_genotype(genotype: &dyn Genotype) -> io::Result<Vec<i32>> {
    let mut dst = Vec::new();
    encode_genotype_into(genotype, &mut dst)?;
    Ok(dst)
}

fn encode_genotype_into(genotype: &dyn Genotype, dst: &mut Vec<i32>) -> io::Result<()> {
    let start = dst.len();

    for result in genotype.iter() {
        let (position, phasing) = result?;
        dst.push(encode_allele(position, phasing)?);
    }

    if dst.len() == start {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "empty genotype",
        ))
    } else {
        Ok(())
    }
}

fn encode_allele(position: Option<usize>, phasing: Phasing) -> io::Result<i32> {
    let mut n = match position {
        // n = (i + 1) << 1
        Some(i) => i32::try_from(i)
            .ok()
            .and_then(|j| j.checked_add(1))
            .and_then(|j| j.checked_mul(2))
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "allele position overflow")
            })?,
        None => 0,
    };

    if phasing == Phasing::Phased {
        n |= 0x01;
    }

    Ok(n)
}

fn write_int8_genotype_values(
    writer: &mut Vec<u8>,
    raw_values: &[i32],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::Int8(max_len)))?;

    write_padded(
        writer,
        raw_values,
        lens,
        max_len,
        |n| (n as i8).to_le_bytes(),
        i8::from(Int8::EndOfVector).to_le_bytes(),
    );

    Ok(())
}

fn write_int16_genotype_values(
    writer: &mut Vec<u8>,
    raw_values: &[i32],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::Int16(max_len)))?;

    write_padded(
        writer,
        raw_values,
        lens,
        max_len,
        |n| (n as i16).to_le_bytes(),
        i16::from(Int16::EndOfVector).to_le_bytes(),
    );

    Ok(())
}

fn write_int32_genotype_values(
    writer: &mut Vec<u8>,
    raw_values: &[i32],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()> {
    write_type(writer, Some(Type::Int32(max_len)))?;

    write_padded(
        writer,
        raw_values,
        lens,
        max_len,
        i32::to_le_bytes,
        i32::from(Int32::EndOfVector).to_le_bytes(),
    );

    Ok(())
}

#[cfg(test)]
mod tests {
    use noodles_vcf::{
        header::record::value::map::format::{self, Number},
        variant::record_buf::samples::sample::Value as ValueBuf,
    };

    use super::*;

    #[test]
    fn test_write_raw_genotypes_matches_write_genotype_values() -> io::Result<()> {
        use noodles_vcf::{
            header::record::value::map::format::Type as FormatType,
            record::samples::series::value::parse_value_as,
        };

        let srcs = [
            "0", ".", "9", "0/1", "1|0", "./.", ".|1", "9/9", "a", "0/a", "0-1", "10/1", "0/1/2",
            "|0", "/0|1", "0|1/2", "",
        ];

        for src in srcs {
            let mut actual = Vec::new();
            let actual = write_raw_genotypes(
                &mut actual,
                &[Some(src), Some("0/0")],
                &mut Vec::new(),
                &mut Vec::new(),
            )
            .map(|_| actual);

            let mut expected = Vec::new();
            let expected = [src, "0/0"]
                .into_iter()
                .map(|s| parse_value_as(s, "GT", || (Number::Count(1), FormatType::String)))
                .collect::<io::Result<Vec<_>>>()
                .and_then(|values| write_genotype_values(&mut expected, &values))
                .map(|_| expected);

            match (actual, expected) {
                (Ok(a), Ok(e)) => assert_eq!(a, e, "{src}"),
                (Err(a), Err(e)) => assert_eq!(a.kind(), e.kind(), "{src}"),
                (a, e) => panic!("{src}: {a:?} != {e:?}"),
            }
        }

        Ok(())
    }

    #[test]
    fn test_write_values_with_integer_values() -> Result<(), Box<dyn std::error::Error>> {
        fn t(
            buf: &mut Vec<u8>,
            format: &Map<Format>,
            values: &[Option<Value<'_>>],
            expected: &[u8],
        ) -> io::Result<()> {
            buf.clear();
            write_values(buf, format, values)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let key = Map::<Format>::new(Number::Count(1), format::Type::Integer, String::new());

        let mut buf = Vec::new();

        let values = [
            Some(Value::Integer(-2147483641)),
            Some(Value::Integer(-2147483640)),
            None,
        ];
        buf.clear();
        assert!(matches!(
            write_values(&mut buf, &key, &values),
            Err(ref e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        let values = [
            Some(Value::Integer(-2147483640)),
            Some(Value::Integer(-2147483639)),
            None,
        ];
        let expected = [
            0x13, // Some(Type::Int32(1))
            0x08, 0x00, 0x00, 0x80, // Some(-2147483640)
            0x09, 0x00, 0x00, 0x80, // Some(-2147483639)
            0x00, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [
            Some(Value::Integer(-32761)),
            Some(Value::Integer(-32760)),
            None,
        ];
        let expected = [
            0x13, // Some(Type::Int32(1))
            0x07, 0x80, 0xff, 0xff, // Some(-32761)
            0x08, 0x80, 0xff, 0xff, // Some(-32760)
            0x00, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [
            Some(Value::Integer(-32760)),
            Some(Value::Integer(-32759)),
            None,
        ];
        let expected = [
            0x12, // Some(Type::Int16(1))
            0x08, 0x80, // Some(-32760)
            0x09, 0x80, // Some(-32759)
            0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [Some(Value::Integer(-121)), Some(Value::Integer(-120)), None];
        let expected = [
            0x12, // Some(Type::Int16(1))
            0x87, 0xff, // Some(-121)
            0x88, 0xff, // Some(-120)
            0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [Some(Value::Integer(-120)), Some(Value::Integer(-119)), None];
        let expected = [
            0x11, // Some(Type::Int8(1))
            0x88, // Some(-120)
            0x89, // Some(-119)
            0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [
            Some(Value::Integer(-1)),
            Some(Value::Integer(0)),
            Some(Value::Integer(1)),
            None,
        ];
        let expected = [
            0x11, // Some(Type::Int8(1))
            0xff, // Some(-1)
            0x00, // Some(0)
            0x01, // Some(1)
            0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [Some(Value::Integer(126)), Some(Value::Integer(127)), None];
        let expected = [
            0x11, // Some(Type::Int8(1))
            0x7e, // Some(126)
            0x7f, // Some(127)
            0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [Some(Value::Integer(127)), Some(Value::Integer(128)), None];
        let expected = [
            0x12, // Some(Type::Int16(1))
            0x7f, 0x00, // Some(127)
            0x80, 0x00, // Some(128)
            0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [
            Some(Value::Integer(32766)),
            Some(Value::Integer(32767)),
            None,
        ];
        let expected = [
            0x12, // Some(Type::Int16(1))
            0xfe, 0x7f, // Some(32766)
            0xff, 0x7f, // Some(32767)
            0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [
            Some(Value::Integer(32767)),
            Some(Value::Integer(32768)),
            None,
        ];
        let expected = [
            0x13, // Some(Type::Int32(1))
            0xff, 0x7f, 0x00, 0x00, // Some(32767)
            0x00, 0x80, 0x00, 0x00, // Some(32768)
            0x00, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        let values = [
            Some(Value::Integer(2147483646)),
            Some(Value::Integer(2147483647)),
            None,
        ];
        let expected = [
            0x13, // Some(Type::Int32(1))
            0xfe, 0xff, 0xff, 0x7f, // Some(2147483646)
            0xff, 0xff, 0xff, 0x7f, // Some(2147483647)
            0x00, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &key, &values, &expected)?;

        Ok(())
    }

    #[test]
    fn test_write_values_with_integer_array_values() -> Result<(), Box<dyn std::error::Error>> {
        fn t(
            buf: &mut Vec<u8>,
            format: &Map<Format>,
            values: &[Option<Value>],
            expected: &[u8],
        ) -> io::Result<()> {
            buf.clear();
            write_values(buf, format, values)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let format = Map::<Format>::new(Number::Count(2), format::Type::Integer, String::new());

        let mut buf = Vec::new();

        let value_0 = ValueBuf::from(vec![Some(-2147483641), Some(-2147483640)]);
        let value_1 = ValueBuf::from(vec![Some(-2147483639), None]);
        let value_2 = ValueBuf::from(vec![Some(-2147483638)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        buf.clear();
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(ref e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        let value_0 = ValueBuf::from(vec![Some(-2147483640), Some(-2147483639)]);
        let value_1 = ValueBuf::from(vec![Some(-2147483638), None]);
        let value_2 = ValueBuf::from(vec![Some(-2147483637)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        #[rustfmt::skip]
        let expected = [
            0x23, // Some(Type::Int32(2))
            0x08, 0x00, 0x00, 0x80, 0x09, 0x00, 0x00, 0x80, // Some([Some(-2147483640), Some(-2147483639)])
            0x0a, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, // Some([Some(-2147483638), None])
            0x0b, 0x00, 0x00, 0x80, 0x01, 0x00, 0x00, 0x80, // Some([Some(-2147483637)])
            0x00, 0x00, 0x00, 0x80, 0x01, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(-32761), Some(-32760)]);
        let value_1 = ValueBuf::from(vec![Some(-32759), None]);
        let value_2 = ValueBuf::from(vec![Some(-32758)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        #[rustfmt::skip]
        let expected = [
            0x23, // Some(Type::Int32(2))
            0x07, 0x80, 0xff, 0xff, 0x08, 0x80, 0xff, 0xff, // Some([Some(-32761), Some(-32760)])
            0x09, 0x80, 0xff, 0xff, 0x00, 0x00, 0x00, 0x80, // Some([Some(-32759), None])
            0x0a, 0x80, 0xff, 0xff, 0x01, 0x00, 0x00, 0x80, // Some([Some(-32761)])
            0x00, 0x00, 0x00, 0x80, 0x01, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(-32760), Some(-32759)]);
        let value_1 = ValueBuf::from(vec![Some(-32758), None]);
        let value_2 = ValueBuf::from(vec![Some(-32757)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x22, // Some(Type::Int16(2))
            0x08, 0x80, 0x09, 0x80, // Some([Some(-32760), Some(-32759)])
            0x0a, 0x80, 0x00, 0x80, // Some([Some(-32758), None])
            0x0b, 0x80, 0x01, 0x80, // Some([Some(-32757)])
            0x00, 0x80, 0x01, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(-121), Some(-120)]);
        let value_1 = ValueBuf::from(vec![Some(-119), None]);
        let value_2 = ValueBuf::from(vec![Some(-118)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x22, // Some(Type::Int16(2))
            0x87, 0xff, 0x88, 0xff, // Some([Some(-121), Some(-120)])
            0x89, 0xff, 0x00, 0x80, // Some([Some(-119), None])
            0x8a, 0xff, 0x01, 0x80, // Some([Some(-118)])
            0x00, 0x80, 0x01, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(-120), Some(-119)]);
        let value_1 = ValueBuf::from(vec![Some(-118), None]);
        let value_2 = ValueBuf::from(vec![Some(-117)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x21, // Some(Type::Int8(2))
            0x88, 0x89, // Some([Some(-120), Some(-119)])
            0x8a, 0x80, // Some([Some(-118), None])
            0x8b, 0x81, // Some([Some(-117)])
            0x80, 0x81, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(-1), Some(0)]);
        let value_1 = ValueBuf::from(vec![Some(1), None]);
        let value_2 = ValueBuf::from(vec![Some(2)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x21, // Some(Type::Int8(2))
            0xff, 0x00, // Some([Some(-1), Some(0)])
            0x01, 0x80, // Some([Some(1), None])
            0x02, 0x81, // Some([Some(2)])
            0x80, 0x81, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(124), Some(125)]);
        let value_1 = ValueBuf::from(vec![Some(126), None]);
        let value_2 = ValueBuf::from(vec![Some(127)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x21, // Some(Type::Int8(2))
            0x7c, 0x7d, // Some([Some(124), Some(125)])
            0x7e, 0x80, // Some([Some(126), None])
            0x7f, 0x81, // Some([Some(127)])
            0x80, 0x81, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(125), Some(126)]);
        let value_1 = ValueBuf::from(vec![Some(127), None]);
        let value_2 = ValueBuf::from(vec![Some(128)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x22, // Some(Type::Int16(2))
            0x7d, 0x00, 0x7e, 0x00, // Some([Some(125), Some(126)])
            0x7f, 0x00, 0x00, 0x80, // Some([Some(127), None])
            0x80, 0x00, 0x01, 0x80, // Some([Some(128)])
            0x00, 0x80, 0x01, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(32764), Some(32765)]);
        let value_1 = ValueBuf::from(vec![Some(32766), None]);
        let value_2 = ValueBuf::from(vec![Some(32767)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        let expected = [
            0x22, // Some(Type::Int16(2))
            0xfc, 0x7f, 0xfd, 0x7f, // Some([Some(32764), Some(32765)])
            0xfe, 0x7f, 0x00, 0x80, // Some([Some(32766), None])
            0xff, 0x7f, 0x01, 0x80, // Some([Some(32767)])
            0x00, 0x80, 0x01, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(32765), Some(32766)]);
        let value_1 = ValueBuf::from(vec![Some(32767), None]);
        let value_2 = ValueBuf::from(vec![Some(32768)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        #[rustfmt::skip]
        let expected = [
            0x23, // Some(Type::Int32(2))
            0xfd, 0x7f, 0x00, 0x00, 0xfe, 0x7f, 0x00, 0x00, // Some([Some(32765), Some(32766)])
            0xff, 0x7f, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80, // Some([Some(32767), None])
            0x00, 0x80, 0x00, 0x00, 0x01, 0x00, 0x00, 0x80, // Some([Some(32768)])
            0x00, 0x00, 0x00, 0x80, 0x01, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let value_0 = ValueBuf::from(vec![Some(2147483644), Some(2147483645)]);
        let value_1 = ValueBuf::from(vec![Some(2147483646), None]);
        let value_2 = ValueBuf::from(vec![Some(2147483647)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        #[rustfmt::skip]
        let expected = [
            0x23, // Some(Type::Int32(2))
            0xfc, 0xff, 0xff, 0x7f, 0xfd, 0xff, 0xff, 0x7f, // Some([Some(2147483645), Some(2147483645)])
            0xfe, 0xff, 0xff, 0x7f, 0x00, 0x00, 0x00, 0x80, // Some([Some(2147483646), None])
            0xff, 0xff, 0xff, 0x7f, 0x01, 0x00, 0x00, 0x80, // Some([Some(2147483647)])
            0x00, 0x00, 0x00, 0x80, 0x01, 0x00, 0x00, 0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        let values = [None, None];
        let expected = [
            0x11, // Some(Type::Int8(1))
            0x80, // None
            0x80, // None
        ];
        t(&mut buf, &format, &values, &expected)?;

        buf.clear();
        let value_0 = ValueBuf::from(Vec::<Option<i32>>::new());
        let values = [Some((&value_0).into())];
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_values_with_float_values() -> Result<(), Box<dyn std::error::Error>> {
        let mut buf = Vec::new();

        let format = Map::<Format>::new(Number::Count(1), format::Type::Float, String::new());

        buf.clear();
        let values = [Some(Value::Float(0.0)), Some(Value::Float(1.0)), None];
        write_values(&mut buf, &format, &values)?;

        let expected = [
            0x15, // Some(Type::Float(1))
            0x00, 0x00, 0x00, 0x00, // Some(0.0)
            0x00, 0x00, 0x80, 0x3f, // Some(1.0)
            0x01, 0x00, 0x80, 0x7f, // None
        ];

        assert_eq!(buf, expected);

        buf.clear();
        let values = [Some(Value::Float(f32::from(Float::Missing)))];
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_values_with_float_array_values() -> Result<(), Box<dyn std::error::Error>> {
        let mut buf = Vec::new();

        let format = Map::<Format>::new(Number::Count(2), format::Type::Float, String::new());

        buf.clear();
        let value_0 = ValueBuf::from(vec![Some(0.0), Some(1.0)]);
        let value_1 = ValueBuf::from(vec![Some(0.0), None]);
        let value_2 = ValueBuf::from(vec![Some(0.0)]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];
        write_values(&mut buf, &format, &values)?;

        let expected = [
            0x25, // Some(Type::Float(2))
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80, 0x3f, // Some([Some(0.0), Some(1.0)])
            0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x80, 0x7f, // Some([Some(0.0), None])
            0x00, 0x00, 0x00, 0x00, 0x02, 0x00, 0x80, 0x7f, // Some([Some(0.0)])
            0x01, 0x00, 0x80, 0x7f, 0x02, 0x00, 0x80, 0x7f, // None
        ];

        assert_eq!(buf, expected);

        buf.clear();
        let values = [None, None];
        let expected = [
            0x15, // Some(Type::Float(1))
            0x01, 0x00, 0x80, 0x7f, // None
            0x01, 0x00, 0x80, 0x7f, // None
        ];
        write_values(&mut buf, &format, &values)?;
        assert_eq!(buf, expected);

        buf.clear();
        let value_0 = ValueBuf::from(Vec::<Option<f32>>::new());
        let values = [Some((&value_0).into())];
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        buf.clear();
        let value_0 = ValueBuf::from(vec![Some(f32::from(Float::Missing))]);
        let values = [Some((&value_0).into())];
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_values_with_character_values() -> Result<(), Box<dyn std::error::Error>> {
        let format = Map::<Format>::new(Number::Count(1), format::Type::Character, String::new());

        let values = [
            Some(Value::Character('n')),
            Some(Value::Character('d')),
            None,
        ];

        let mut buf = Vec::new();
        write_values(&mut buf, &format, &values)?;

        let expected = [
            0x17, // Some(Type::String(1))
            0x6e, // Some('n')
            0x64, // Some('d')
            0x2e, // None
        ];

        assert_eq!(buf, expected);

        for c in ['.', '\0'] {
            buf.clear();
            let values = [Some(Value::Character(c))];
            assert!(matches!(
                write_values(&mut buf, &format, &values),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_values_with_character_array_values() -> Result<(), Box<dyn std::error::Error>> {
        let format = Map::<Format>::new(Number::Count(2), format::Type::Character, String::new());

        let value_0 = ValueBuf::from(vec![Some('n'), Some('d')]);
        let value_1 = ValueBuf::from(vec![Some('l'), None]);
        let value_2 = ValueBuf::from(vec![Some('s')]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];

        let mut buf = Vec::new();
        write_values(&mut buf, &format, &values)?;

        let expected = [
            0x37, // Some(Type::String(1))
            b'n', b',', b'd', // Some([Some('n'), Some('d')])
            b'l', b',', b'.', // Some([Some('d'), None])
            b's', 0x00, 0x00, // Some([Some('s')])
            b'.', 0x00, 0x00, // None
        ];

        assert_eq!(buf, expected);

        buf.clear();
        let values = [None, None];
        write_values(&mut buf, &format, &values)?;
        let expected = [
            0x17, // Some(Type::String(1))
            b'.', // None
            b'.', // None
        ];
        assert_eq!(buf, expected);

        buf.clear();
        let value_0 = ValueBuf::from(Vec::<Option<char>>::new());
        let values = [Some((&value_0).into())];
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        for c in ['.', ',', '\0'] {
            buf.clear();
            let value_0 = ValueBuf::from(vec![Some(c)]);
            let values = [Some((&value_0).into())];
            assert!(matches!(
                write_values(&mut buf, &format, &values),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_values_with_string_values() -> Result<(), Box<dyn std::error::Error>> {
        let format = Map::<Format>::new(Number::Count(1), format::Type::String, String::new());

        let value_0 = ValueBuf::from("n");
        let value_1 = ValueBuf::from("ndl");
        let value_2 = ValueBuf::from("ndls");
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];

        let mut buf = Vec::new();
        write_values(&mut buf, &format, &values)?;

        let expected = [
            0x47, // Some(Type::String(4))
            b'n', 0x00, 0x00, 0x00, // Some("n")
            b'n', b'd', b'l', 0x00, // Some("ndl")
            b'n', b'd', b'l', b's', // Some("ndls")
            b'.', 0x00, 0x00, 0x00, // None
        ];

        assert_eq!(buf, expected);

        buf.clear();
        let values = [None, None];
        let expected = [
            0x17, // Some(Type::String(1))
            b'.', // None
            b'.', // None
        ];
        write_values(&mut buf, &format, &values)?;
        assert_eq!(buf, expected);

        for s in ["", ".", "n\0d"] {
            buf.clear();
            let value_0 = ValueBuf::from(s);
            let values = [Some((&value_0).into()), None];
            assert!(matches!(
                write_values(&mut buf, &format, &values),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_values_with_string_array_values() -> Result<(), Box<dyn std::error::Error>> {
        let format = Map::<Format>::new(Number::Count(2), format::Type::String, String::new());

        let value_0 = ValueBuf::from(vec![Some(String::from("n")), Some(String::from("nd"))]);
        let value_1 = ValueBuf::from(vec![Some(String::from("ndls")), None]);
        let value_2 = ValueBuf::from(vec![Some(String::from("nd"))]);
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
            None,
        ];

        let mut buf = Vec::new();
        write_values(&mut buf, &format, &values)?;

        let expected = [
            0x67, // Some(Type::String(6))
            b'n', b',', b'n', b'd', 0x00, 0x00, // Some([Some("n"), Some("nd")])
            b'n', b'd', b'l', b's', b',', b'.', // Some([Some("ndls"), None])
            b'n', b'd', 0x00, 0x00, 0x00, 0x00, // Some([Some("nd")])
            b'.', 0x00, 0x00, 0x00, 0x00, 0x00, // None
        ];

        assert_eq!(buf, expected);

        buf.clear();
        let values = [None, None];
        write_values(&mut buf, &format, &values)?;
        let expected = [
            0x17, // Some(Type::String(1))
            b'.', // None
            b'.', // None
        ];
        assert_eq!(buf, expected);

        buf.clear();
        let value_0 = ValueBuf::from(Vec::<Option<String>>::new());
        let values = [Some((&value_0).into())];
        assert!(matches!(
            write_values(&mut buf, &format, &values),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        for s in ["", ".", "n,d", "n\0d"] {
            buf.clear();
            let value_0 = ValueBuf::from(vec![Some(String::from(s))]);
            let values = [Some((&value_0).into())];
            assert!(matches!(
                write_values(&mut buf, &format, &values),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }

    #[test]
    fn test_write_genotype_values() -> io::Result<()> {
        let mut buf = Vec::new();

        // Int8
        let value_0 = ValueBuf::from("0/1");
        let value_1 = ValueBuf::from("1/1");
        let value_2 = ValueBuf::from("0/0");
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
        ];

        buf.clear();
        write_genotype_values(&mut buf, &values)?;

        let expected = [
            0x21, // Some(Type::Int8(2))
            0x02, 0x04, // "0/1"
            0x04, 0x04, // "1/1"
            0x02, 0x02, // "0/0"
        ];

        assert_eq!(buf, expected);

        // Int16
        let value_0 = ValueBuf::from("0|127");
        let value_1 = ValueBuf::from("127");
        let values = [Some((&value_0).into()), Some((&value_1).into())];

        buf.clear();
        write_genotype_values(&mut buf, &values)?;

        let expected = [
            0x22, // Some(Type::Int16(2))
            0x03, 0x00, 0x01, 0x01, // "0|127"
            0x01, 0x01, 0x01, 0x80, // "127"
        ];

        assert_eq!(buf, expected);

        // Int32
        let value_0 = ValueBuf::from("0|16384");
        let value_1 = ValueBuf::from("16384");
        let values = [Some((&value_0).into()), Some((&value_1).into())];

        buf.clear();
        write_genotype_values(&mut buf, &values)?;

        let expected = [
            0x23, // Some(Type::Int32(2))
            0x03, 0x00, 0x00, 0x00, 0x03, 0x80, 0x00, 0x00, // "0|16384"
            0x03, 0x80, 0x00, 0x00, 0x01, 0x00, 0x00, 0x80, // "16384"
        ];

        assert_eq!(buf, expected);

        Ok(())
    }

    #[test]
    fn test_write_genotype_values_with_padding() -> io::Result<()> {
        let value_0 = ValueBuf::from("0");
        let value_1 = ValueBuf::from("0/1");
        let value_2 = ValueBuf::from("0/1/2");
        let values = [
            Some((&value_0).into()),
            Some((&value_1).into()),
            Some((&value_2).into()),
        ];

        let mut buf = Vec::new();
        write_genotype_values(&mut buf, &values)?;

        let expected = [
            0x31, // Some(Type::Int8(3))
            0x03, 0x81, 0x81, // "0"
            0x02, 0x04, 0x81, // "0/1"
            0x02, 0x04, 0x06, // "0/1/2"
        ];

        assert_eq!(buf, expected);

        Ok(())
    }

    #[test]
    fn test_write_genotype_values_with_missing() -> io::Result<()> {
        let mut buf = Vec::new();

        let value_0 = ValueBuf::from("0/1");
        let values = [Some((&value_0).into()), None];

        buf.clear();
        write_genotype_values(&mut buf, &values)?;

        let expected = [
            0x21, // Some(Type::Int8(2))
            0x02, 0x04, // "0/1"
            0x00, 0x81, // None
        ];

        assert_eq!(buf, expected);

        let values = [None, None];

        buf.clear();
        write_genotype_values(&mut buf, &values)?;

        let expected = [
            0x11, // Some(Type::Int8(1))
            0x00, // None
            0x00, // None
        ];

        assert_eq!(buf, expected);

        Ok(())
    }

    #[test]
    fn test_encode_genotype_str() -> io::Result<()> {
        assert_eq!(encode_genotype_str("0/1")?, [0x02, 0x04]);
        assert_eq!(encode_genotype_str("0|1")?, [0x03, 0x05]);
        assert_eq!(encode_genotype_str("./.")?, [0x00, 0x00]);
        assert_eq!(encode_genotype_str("0")?, [0x03]);
        assert_eq!(encode_genotype_str("1")?, [0x05]);
        assert_eq!(encode_genotype_str("0/1/2")?, [0x02, 0x04, 0x06]);
        assert_eq!(encode_genotype_str("0/1|2")?, [0x02, 0x04, 0x07]);
        assert_eq!(encode_genotype_str("|0/1")?, [0x03, 0x04]);
        assert_eq!(encode_genotype_str("/0|1")?, [0x02, 0x05]);
        assert_eq!(encode_genotype_str(".|.")?, [0x01, 0x01]);
        assert_eq!(encode_genotype_str("0|.")?, [0x03, 0x01]);

        Ok(())
    }

    #[test]
    fn test_encode_genotype() -> Result<(), Box<dyn std::error::Error>> {
        use noodles_vcf::variant::{
            record::samples::series::value::genotype::Phasing,
            record_buf::samples::sample::value::{Genotype as GenotypeBuf, genotype::Allele},
        };

        let genotype = &[
            Allele::new(Some(0), Phasing::Unphased),
            Allele::new(Some(1), Phasing::Unphased),
        ]
        .into_iter()
        .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x02, 0x04]);

        let genotype = &[
            Allele::new(Some(0), Phasing::Phased),
            Allele::new(Some(1), Phasing::Phased),
        ]
        .into_iter()
        .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x03, 0x05]);

        let genotype = &[
            Allele::new(None, Phasing::Unphased),
            Allele::new(None, Phasing::Unphased),
        ]
        .into_iter()
        .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x00, 0x00]);

        let genotype = &[Allele::new(Some(0), Phasing::Phased)]
            .into_iter()
            .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x03]);

        let genotype = &[Allele::new(Some(1), Phasing::Phased)]
            .into_iter()
            .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x05]);

        let genotype = &[
            Allele::new(Some(0), Phasing::Unphased),
            Allele::new(Some(1), Phasing::Unphased),
            Allele::new(Some(2), Phasing::Unphased),
        ]
        .into_iter()
        .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x02, 0x04, 0x06]);

        let genotype = &[
            Allele::new(Some(0), Phasing::Unphased),
            Allele::new(Some(1), Phasing::Unphased),
            Allele::new(Some(2), Phasing::Phased),
        ]
        .into_iter()
        .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x02, 0x04, 0x07]);

        let genotype = &[
            Allele::new(None, Phasing::Phased),
            Allele::new(None, Phasing::Phased),
        ]
        .into_iter()
        .collect();
        assert_eq!(encode_genotype(&genotype)?, [0x01, 0x01]);

        let genotype = &GenotypeBuf::default();
        assert!(matches!(
            encode_genotype(&genotype),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_encode_allele() -> io::Result<()> {
        assert_eq!(encode_allele(None, Phasing::Unphased)?, 0x00);
        assert_eq!(encode_allele(None, Phasing::Phased)?, 0x01);
        assert_eq!(encode_allele(Some(0), Phasing::Unphased)?, 0x02);
        assert_eq!(encode_allele(Some(0), Phasing::Phased)?, 0x03);

        #[cfg(not(target_pointer_width = "16"))]
        {
            const MAX: usize = ((i32::MAX >> 1) - 1) as usize;

            assert_eq!(encode_allele(Some(MAX), Phasing::Unphased)?, i32::MAX - 1);
            assert_eq!(encode_allele(Some(MAX), Phasing::Phased)?, i32::MAX);

            assert!(matches!(
                encode_allele(Some(MAX + 1), Phasing::Unphased),
                Err(e) if e.kind() == io::ErrorKind::InvalidInput
            ));
        }

        Ok(())
    }
}
