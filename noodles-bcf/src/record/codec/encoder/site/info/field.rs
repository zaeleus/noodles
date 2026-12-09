mod key;
mod value;

use std::io::{self, Write};

use noodles_vcf::{header::string_maps::StringStringMap, variant::record::info::field::Value};

pub(super) use self::value::ArrayBufs;
use self::{
    key::write_key,
    value::{write_raw_float_array_value, write_raw_integer_array_value, write_value},
};
use crate::record::codec::encoder::string_map::write_string_map_index;

pub(super) fn write_field<W>(
    writer: &mut W,
    string_string_map: &StringStringMap,
    key: &str,
    value: Option<Value<'_>>,
) -> io::Result<usize>
where
    W: Write,
{
    let i = write_key(writer, string_string_map, key)?;
    write_value(writer, value)?;
    Ok(i)
}

/// Writes a field whose key's string map index is already known.
pub(super) fn write_indexed_field<W>(
    writer: &mut W,
    index: usize,
    value: Option<Value<'_>>,
) -> io::Result<()>
where
    W: Write,
{
    write_string_map_index(writer, index)?;
    write_value(writer, value)
}

/// Writes an Integer (`is_integer`) or Float array field from its raw, non-empty, non-missing text.
pub(super) fn write_indexed_raw_array_field<W>(
    writer: &mut W,
    index: usize,
    src: &str,
    is_integer: bool,
    bufs: &mut ArrayBufs,
) -> io::Result<()>
where
    W: Write,
{
    write_string_map_index(writer, index)?;

    if is_integer {
        write_raw_integer_array_value(writer, src, &mut bufs.integers)
    } else {
        write_raw_float_array_value(writer, src, &mut bufs.floats)
    }
}
