mod field;

use std::io::{self, Write};

use noodles_vcf::{
    self as vcf,
    header::{
        StringMaps,
        record::value::map::info::{Number, Type},
    },
    record::info::field::{next, parse_value, parse_value_as},
    variant::record::Info,
};

use self::field::{ArrayBufs, write_field, write_indexed_field, write_indexed_raw_array_field};

/// The INFO key lookups and array scratch a writer keeps across records.
#[derive(Default)]
pub struct InfoKeyCache {
    /// The ordered union of the INFO keys seen so far: each key's index in the header's INFO map
    /// and in the string map. A hit is checked by comparing both keys.
    keys: Vec<(usize, usize)>,
    bufs: ArrayBufs,
}

pub fn write_info<W, I>(
    writer: &mut W,
    header: &vcf::Header,
    string_maps: &StringMaps,
    info: I,
    cache: &mut InfoKeyCache,
) -> io::Result<()>
where
    W: Write,
    I: Info,
{
    let InfoKeyCache { keys: cache, bufs } = cache;

    if let Some(mut src) = info.as_text() {
        let strings = string_maps.strings();
        // shortcut: bounds the union if records reorder keys pathologically; misses then take the
        // plain lookups.
        let max_len = 2 * header.infos().len() + 8;
        let mut p = 0;

        while let Some(result) = next(&mut src) {
            let (key, raw_value) = result?;

            // Scan forward from the last hit: records keep their keys in one order, skipping some.
            let hit = cache.get(p..).and_then(|rest| {
                rest.iter().enumerate().find_map(|(q, &(ii, si))| {
                    let (k, info) = header.infos().get_index(ii)?;
                    (k == key && strings.get_index(si) == Some(key))
                        .then(|| (p + q, (info.number(), info.ty()), si))
                })
            });

            if let Some((q, definition, si)) = hit {
                match (definition, raw_value) {
                    // Integer and Float arrays are written from the raw text, as parse_value_as
                    // would parse them, without boxing it.
                    ((number, ty @ (Type::Integer | Type::Float)), Some(v))
                        if !matches!(number, Number::Count(0 | 1)) && v != "." && !v.is_empty() =>
                    {
                        write_indexed_raw_array_field(writer, si, v, ty == Type::Integer, bufs)?
                    }
                    _ => {
                        let value = parse_value_as(raw_value, Some(definition))?;
                        write_indexed_field(writer, si, value)?;
                    }
                }

                p = q + 1;
            } else {
                let value = parse_value(header, key, raw_value)?;
                let si = write_field(writer, strings, key, value)?;

                if let Some(ii) = header.infos().get_index_of(key)
                    && cache.len() < max_len
                {
                    cache.insert(p, (ii, si));
                    p += 1;
                }
            }
        }

        return Ok(());
    }

    for result in info.iter(header) {
        let (key, value) = result?;
        write_field(writer, string_maps.strings(), key, value)?;
    }

    Ok(())
}
