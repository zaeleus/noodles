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
    io::writer::num::{write_f32_le, write_i8, write_i16_le, write_i32_le, write_u8},
    record::codec::{
        encoder::value::write_type,
        value::{Float, Int8, Int16, Int32, Type},
    },
};

const DELIMITER: char = ',';
const MISSING: char = '.';
const NUL: u8 = 0x00;

pub(super) fn write_values<W>(
    writer: &mut W,
    format: &Map<Format>,
    values: &[Option<Value<'_>>],
) -> io::Result<()>
where
    W: Write,
{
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

fn write_integer_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_int8_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_int16_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_int32_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_integer_array_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
    let mut max_len: Option<usize> = None;
    let (mut min, mut max) = (i32::MAX, i32::MIN);

    for value in values {
        match value {
            Some(Value::Array(Array::Integer(vs))) => {
                if vs.len() == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "samples field integer array cannot be empty",
                    ));
                }

                max_len = Some(max_len.unwrap_or_default().max(vs.len()));

                for result in vs.iter() {
                    let v = result?;
                    let n = v.unwrap_or_default();
                    min = min.min(n);
                    max = max.max(n);
                }
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Integer), got {v:?}"),
                ));
            }
            None => {
                max_len = Some(max_len.unwrap_or_default().max(1));
            }
        }
    }

    let max_len = max_len.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "missing integer array values")
    })?;

    if min >= i32::from(Int8::MIN_VALUE) {
        if max <= i32::from(Int8::MAX_VALUE) {
            write_int8_array_values(writer, values, max_len)
        } else if max <= i32::from(Int16::MAX_VALUE) {
            write_int16_array_values(writer, values, max_len)
        } else {
            write_int32_array_values(writer, values, max_len)
        }
    } else if min >= i32::from(Int16::MIN_VALUE) {
        if max <= i32::from(Int16::MAX_VALUE) {
            write_int16_array_values(writer, values, max_len)
        } else {
            write_int32_array_values(writer, values, max_len)
        }
    } else if min >= Int32::MIN_VALUE {
        write_int32_array_values(writer, values, max_len)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid samples field integer array value: {min}"),
        ))
    }
}

fn write_int8_array_values<W>(
    writer: &mut W,
    values: &[Option<Value<'_>>],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int8(max_len)))?;

    for value in values {
        let len = match value {
            Some(Value::Array(Array::Integer(vs))) => {
                for result in vs.iter() {
                    let v = result?;

                    let n = match v {
                        Some(n) => i8::try_from(n)
                            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?,
                        None => i8::from(Int8::Missing),
                    };

                    write_i8(writer, n)?;
                }

                vs.len()
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Integer), got {v:?}"),
                ));
            }
            None => {
                write_i8(writer, i8::from(Int8::Missing))?;
                1
            }
        };

        if len < max_len {
            for _ in 0..(max_len - len) {
                write_i8(writer, i8::from(Int8::EndOfVector))?;
            }
        }
    }

    Ok(())
}

fn write_int16_array_values<W>(
    writer: &mut W,
    values: &[Option<Value<'_>>],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int16(max_len)))?;

    for value in values {
        let len = match value {
            Some(Value::Array(Array::Integer(vs))) => {
                for result in vs.iter() {
                    let v = result?;

                    let n = match v {
                        Some(n) => i16::try_from(n)
                            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?,
                        None => i16::from(Int16::Missing),
                    };

                    write_i16_le(writer, n)?;
                }

                vs.len()
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Integer), got {v:?}"),
                ));
            }
            None => {
                write_i16_le(writer, i16::from(Int16::Missing))?;
                1
            }
        };

        if len < max_len {
            for _ in 0..(max_len - len) {
                write_i16_le(writer, i16::from(Int16::EndOfVector))?;
            }
        }
    }

    Ok(())
}

fn write_int32_array_values<W>(
    writer: &mut W,
    values: &[Option<Value<'_>>],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int32(max_len)))?;

    for value in values {
        let len = match value {
            Some(Value::Array(Array::Integer(vs))) => {
                for result in vs.iter() {
                    let v = result?;

                    let n = match v {
                        Some(n) => n,
                        None => i32::from(Int32::Missing),
                    };

                    write_i32_le(writer, n)?;
                }

                vs.len()
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::Integer), got {v:?}"),
                ));
            }
            None => {
                write_i32_le(writer, i32::from(Int32::Missing))?;
                1
            }
        };

        if len < max_len {
            for _ in 0..(max_len - len) {
                write_i32_le(writer, i32::from(Int32::EndOfVector))?;
            }
        }
    }

    Ok(())
}

fn write_float_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_float_array_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_character_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_character_array_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_string_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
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

fn write_string_array_values<W>(writer: &mut W, values: &[Option<Value<'_>>]) -> io::Result<()>
where
    W: Write,
{
    let mut raw_strings = Vec::with_capacity(values.len());

    for value in values {
        match value {
            Some(Value::Array(Array::String(vs))) => {
                if vs.len() == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "samples field string array cannot be empty",
                    ));
                }

                let mut s = String::new();

                for (i, result) in vs.iter().enumerate() {
                    if i > 0 {
                        s.push(DELIMITER);
                    }

                    match result? {
                        Some(t) => {
                            if t.is_empty() || t == "." || t.contains([DELIMITER, '\0']) {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    format!("invalid samples field string array value: {t:?}"),
                                ));
                            }

                            s.push_str(&t);
                        }
                        None => s.push(MISSING),
                    }
                }

                raw_strings.push(Some(s));
            }
            Some(v) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("type mismatch: expected Array(Array::String), got {v:?}"),
                ));
            }
            None => raw_strings.push(None),
        }
    }

    let string_values: Vec<_> = raw_strings.iter().map(|s| s.as_deref()).collect();
    write_raw_string_values(writer, &string_values)
}

fn write_raw_string_values<W>(writer: &mut W, values: &[Option<&str>]) -> io::Result<()>
where
    W: Write,
{
    let max_len = values
        .iter()
        .map(|value| match value {
            Some(s) => s.len(),
            None => 1,
        })
        .max()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing string values"))?;

    let mut buf = Vec::with_capacity(values.len() * max_len);

    for value in values {
        match value {
            Some(s) => {
                buf.extend(s.bytes());

                if s.len() < max_len {
                    buf.resize(buf.len() + (max_len - s.len()), NUL);
                }
            }
            None => {
                buf.push(b'.');

                if 1 < max_len {
                    buf.resize(buf.len() + (max_len - 1), NUL);
                }
            }
        }
    }

    write_type(writer, Some(Type::String(max_len)))?;
    writer.write_all(&buf)?;

    Ok(())
}

fn write_padded_string_values<W>(
    writer: &mut W,
    src: &[u8],
    lens: &[usize],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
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

fn write_nul_padding<W>(writer: &mut W, len: usize) -> io::Result<()>
where
    W: Write,
{
    for _ in 0..len {
        write_u8(writer, NUL)?;
    }

    Ok(())
}

pub(super) fn write_genotype_values<W>(
    writer: &mut W,
    values: &[Option<Value<'_>>],
) -> io::Result<()>
where
    W: Write,
{
    const MISSING_ALLELE: i32 = 0;

    let mut raw_values = Vec::with_capacity(values.len());
    let mut max_len = 0;
    let mut max = 0;

    for value in values {
        let raw_value = match value {
            Some(Value::String(s)) => encode_genotype_str(s)?,
            Some(Value::Genotype(genotype)) => encode_genotype(genotype.as_ref())?,
            None => vec![MISSING_ALLELE],
            _ => return Err(io::Error::from(io::ErrorKind::InvalidInput)),
        };

        max_len = max_len.max(raw_value.len());

        if let Some(mx) = raw_value.iter().max() {
            max = max.max(*mx);
        }

        raw_values.push(raw_value);
    }

    if max <= i32::from(Int8::MAX_VALUE) {
        write_int8_genotype_values(writer, &raw_values, max_len)
    } else if max <= i32::from(Int16::MAX_VALUE) {
        write_int16_genotype_values(writer, &raw_values, max_len)
    } else {
        write_int32_genotype_values(writer, &raw_values, max_len)
    }
}

fn encode_genotype_str(src: &str) -> io::Result<Vec<i32>> {
    use noodles_vcf::variant::record_buf::samples::sample::value::Genotype as GenotypeBuf;

    let genotype: GenotypeBuf = src
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    encode_genotype(&&genotype)
}

fn encode_genotype(genotype: &dyn Genotype) -> io::Result<Vec<i32>> {
    let values: Vec<_> = genotype
        .iter()
        .map(|result| result.and_then(|(position, phasing)| encode_allele(position, phasing)))
        .collect::<io::Result<_>>()?;

    if values.is_empty() {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "empty genotype",
        ))
    } else {
        Ok(values)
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

fn write_int8_genotype_values<W>(
    writer: &mut W,
    raw_values: &[Vec<i32>],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int8(max_len)))?;

    for raw_value in raw_values {
        let len = raw_value.len();
        let pad = max_len - len;

        for &n in raw_value {
            write_i8(writer, n as i8)?;
        }

        for _ in 0..pad {
            write_i8(writer, i8::from(Int8::EndOfVector))?;
        }
    }

    Ok(())
}

fn write_int16_genotype_values<W>(
    writer: &mut W,
    raw_values: &[Vec<i32>],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int16(max_len)))?;

    for raw_value in raw_values {
        let len = raw_value.len();
        let pad = max_len - len;

        for &n in raw_value {
            write_i16_le(writer, n as i16)?;
        }

        for _ in 0..pad {
            write_i16_le(writer, i16::from(Int16::EndOfVector))?;
        }
    }

    Ok(())
}

fn write_int32_genotype_values<W>(
    writer: &mut W,
    raw_values: &[Vec<i32>],
    max_len: usize,
) -> io::Result<()>
where
    W: Write,
{
    write_type(writer, Some(Type::Int32(max_len)))?;

    for raw_value in raw_values {
        let len = raw_value.len();
        let pad = max_len - len;

        for &n in raw_value {
            write_i32_le(writer, n)?;
        }

        for _ in 0..pad {
            write_i32_le(writer, i32::from(Int32::EndOfVector))?;
        }
    }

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
