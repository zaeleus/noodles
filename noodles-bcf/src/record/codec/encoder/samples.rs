mod key;
mod values;

use std::io;

use noodles_vcf::{self as vcf, header::StringMaps, variant::record::Samples};

use self::{
    key::write_key,
    values::{
        write_genotype_values, write_raw_float_values, write_raw_genotypes,
        write_raw_integer_array_values, write_raw_integer_values, write_raw_string_values,
        write_values,
    },
};

/// Scratch buffers of the raw samples path, kept across records so their allocations are reused;
/// each use clears what it takes.
#[derive(Debug, Default)]
pub struct SampleBufs {
    formats: Vec<usize>,
    ints: Vec<Option<i32>>,
    floats: Vec<Option<f32>>,
    genotypes: Vec<i32>,
    lens: Vec<usize>,
    // Sample-major (start, end) offsets of each sample's first K fields; `NO_FIELD` if absent.
    table: Vec<(usize, usize)>,
}

const NO_FIELD: (usize, usize) = (usize::MAX, 0);

/// Writes samples, reusing `bufs` as scratch.
pub fn write_samples<S>(
    writer: &mut Vec<u8>,
    bufs: &mut SampleBufs,
    header: &vcf::Header,
    string_maps: &StringMaps,
    samples: S,
) -> io::Result<()>
where
    S: Samples,
{
    if let Some(src) = samples.as_text()
        && write_raw_samples(writer, bufs, header, string_maps, &samples, src)?
    {
        return Ok(());
    }

    write_series(writer, header, string_maps, samples)
}

/// Writes samples through the generic series interface.
fn write_series<S>(
    writer: &mut Vec<u8>,
    header: &vcf::Header,
    string_maps: &StringMaps,
    samples: S,
) -> io::Result<()>
where
    S: Samples,
{
    use noodles_vcf::variant::record::samples::keys::key;

    let sample_count = header.sample_names().len();

    for result in samples.series() {
        let series = result?;

        let key = series.name(header)?;
        write_key(writer, string_maps.strings(), key)?;

        // Sized up front to the header's sample count, so pushing does not reallocate.
        let mut values = Vec::with_capacity(sample_count);

        for result in series.iter(header) {
            values.push(result?);
        }

        let format = header.formats().get(key).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "missing FORMAT header record")
        })?;

        if key == key::GENOTYPE {
            write_genotype_values(writer, &values)?;
        } else {
            write_values(writer, format, &values)?;
        }
    }

    Ok(())
}

/// Writes samples from their unparsed VCF text, stepping each sample's fields once; returns
/// `false`, having written nothing, when the generic path must handle the record.
fn write_raw_samples<S>(
    writer: &mut Vec<u8>,
    bufs: &mut SampleBufs,
    header: &vcf::Header,
    string_maps: &StringMaps,
    samples: &S,
    src: &str,
) -> io::Result<bool>
where
    S: Samples,
{
    use noodles_vcf::{
        header::record::value::map::format::{Number, Type},
        record::samples::series::value::parse_value_as,
        variant::record::samples::keys::key,
    };

    if src.is_empty() {
        return Ok(false);
    }

    let SampleBufs {
        formats,
        ints,
        floats,
        genotypes,
        lens,
        table,
    } = bufs;

    // Every key needs its FORMAT record: the generic path's lookups and errors are then the same.
    // Stored as header indices, whose keys equal the record's.
    formats.clear();

    for result in samples.column_names(header) {
        let key = result?;

        match header.formats().get_index_of(key) {
            Some(i) => formats.push(i),
            None => return Ok(false),
        }
    }

    let field_count = formats.len();

    if !build_field_table(src.as_bytes(), field_count, table) {
        return Ok(false); // an empty sample: an error the generic path raises
    }

    let sample_count = table.len().checked_div(field_count).unwrap_or(0);
    let mut fields = Vec::with_capacity(sample_count);
    let mut values = Vec::with_capacity(sample_count);

    for (k, (key, format)) in formats
        .iter()
        .filter_map(|&i| header.formats().get_index(i))
        .enumerate()
    {
        let key = key.as_str();
        write_key(writer, string_maps.strings(), key)?;

        fields.clear();
        fields.extend(
            table[k..]
                .iter()
                .step_by(field_count)
                .map(|&(start, end)| (start != NO_FIELD.0).then(|| &src[start..end])),
        );

        let (number, ty) = (format.number(), format.ty());
        let is_genotype = key == key::GENOTYPE;

        if is_genotype {
            write_raw_genotypes(writer, &fields, genotypes, lens)?;
        } else if ty == Type::Integer && number != Number::Count(1) {
            let no_values = number == Number::Count(0);
            write_raw_integer_array_values(writer, &fields, no_values, ints, lens)?;
        } else if number == Number::Count(1) && ty == Type::Integer {
            write_raw_integer_values(writer, &fields, ints)?;
        } else if number == Number::Count(1) && ty == Type::Float {
            write_raw_float_values(writer, &fields, floats)?;
        } else if number == Number::Count(1)
            && ty == Type::String
            && !fields.iter().flatten().any(|s| s.contains('%'))
        {
            write_raw_string_values(writer, &fields)?;
        } else {
            values.clear();

            for field in &fields {
                let value = match field {
                    Some(s) => parse_value_as(s, key, || (number, ty))?,
                    None => None,
                };

                values.push(value);
            }

            write_values(writer, format, &values)?;
        }
    }

    Ok(true)
}

/// Fills `table` with the offsets of each `\t`-separated sample's first `field_count`
/// `:`-separated fields, in one pass over `src`: `field_count` entries per sample, `NO_FIELD` for a
/// field the sample lacks and for every field of a missing sample (`.`). Returns `false` at an
/// empty sample.
fn build_field_table(src: &[u8], field_count: usize, table: &mut Vec<(usize, usize)>) -> bool {
    table.clear();

    let mut sample_start = 0;
    let mut field_start = 0;
    let mut k = 0;

    for (i, b) in src.iter().copied().chain(*b"\t").enumerate() {
        match b {
            b':' => {
                if k < field_count {
                    table.push((field_start, i));
                }

                k += 1;
                field_start = i + 1;
            }
            b'\t' => {
                let base = table.len() - k.min(field_count);

                match &src[sample_start..i] {
                    b"" => return false,
                    b"." => {}
                    _ if k < field_count => table.push((field_start, i)),
                    _ => {}
                }

                table.resize(base + field_count, NO_FIELD);

                sample_start = i + 1;
                field_start = i + 1;
                k = 0;
            }
            _ => {}
        }
    }

    true
}

#[cfg(test)]
mod tests {
    use noodles_vcf::header::StringMaps;

    use super::*;

    #[test]
    fn test_write_samples() -> Result<(), Box<dyn std::error::Error>> {
        use vcf::{
            header::record::value::Map,
            variant::{record::samples::keys::key, record_buf::samples::sample::Value},
        };

        let header = vcf::Header::builder()
            .add_format(
                key::CONDITIONAL_GENOTYPE_QUALITY,
                Map::from(key::CONDITIONAL_GENOTYPE_QUALITY),
            )
            .add_format(key::READ_DEPTH, Map::from(key::READ_DEPTH))
            .add_sample_name("sample0")
            .add_sample_name("sample1")
            .build();

        let string_maps = StringMaps::try_from(&header)?;

        let genotypes = vcf::variant::record_buf::Samples::new(
            [
                String::from(key::CONDITIONAL_GENOTYPE_QUALITY),
                String::from(key::READ_DEPTH),
            ]
            .into_iter()
            .collect(),
            vec![
                vec![Some(Value::from(13)), Some(Value::from(5))],
                vec![Some(Value::from(8))],
            ],
        );

        let mut buf = Vec::new();
        write_samples(
            &mut buf,
            &mut SampleBufs::default(),
            &header,
            &string_maps,
            &genotypes,
        )?;

        let expected = [
            0x11, // string string map index type = Some(Type::Int(1))
            0x01, // string string map index = Some(1) (GQ)
            0x11, // GQ value type = Some(Type::Int8(1))
            0x0d, // GQ[0] = Some(13)
            0x08, // GQ[1] = Some(8)
            0x11, // string string map index type = Some(Type::Int(1))
            0x02, // string string map index = Some(2) (DP)
            0x11, // DP value type = Some(Type::Int8(1))
            0x05, // DP[0] = Some(5)
            0x80, // DP[1] = None
        ];

        assert_eq!(buf, expected);

        Ok(())
    }

    #[test]
    fn test_write_raw_samples_matches_write_series() -> Result<(), Box<dyn std::error::Error>> {
        use vcf::variant::Record;

        let header: vcf::Header = "\
##fileformat=VCFv4.5
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"\">
##FORMAT=<ID=AB,Number=1,Type=Float,Description=\"\">
##FORMAT=<ID=FA,Number=.,Type=Float,Description=\"\">
##FORMAT=<ID=ST,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=SA,Number=2,Type=String,Description=\"\">
##FORMAT=<ID=CH,Number=1,Type=Character,Description=\"\">
##FORMAT=<ID=CA,Number=.,Type=Character,Description=\"\">
##FORMAT=<ID=Z0,Number=0,Type=Integer,Description=\"\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2
"
        .parse()?;

        let string_maps = StringMaps::try_from(&header)?;

        let cases = [
            ("GT:AD:DP", "0/0:21,0:21\t0|1:3,4:7\t./.:.:."),
            ("GT:AD:DP", "0/1|2:1,,2:5\t/0:.,3:1\t1"),
            ("GT:AD:DP", ".\t0/0:\t0/0:1:2:3:4"),
            ("GT:AD", "0/0:1,2\t:3"),
            ("GT:AD", "0/0:1,x\t1/1:"),
            ("GT:AD", "0/0:99999999999\t1/1:2"),
            ("GT:AD", "0/0:-200,300\t1/1:70000"),
            ("GT", "0/99999\t1/1"),
            ("GT", "0/a\t1/1"),
            ("GT:GT", "0/0:1/1\t0|1"),
            ("DP:AB:FA", "5:0.25:1.5,.\t.:.:.\t300:x:2"),
            ("ST:SA:CH:CA", "a%3Ab:x,y:c:d,e\t.:.:.:.\t%00:.,z:%2E:f"),
            ("CH", "ab\tc"),
            ("Z0", "1\t."),
            ("GT:XX", "0/0:1\t1/1:2"),
            (".", ".\t.\t."),
            ("GT:DP", "0/0:1:2\t0/1"),
        ];

        for (format, samples) in cases {
            let line = format!("sq0\t1\t.\tA\tC,G\t.\t.\t.\t{format}\t{samples}\n");
            let record = vcf::Record::try_from(line.as_bytes())
                .map_err(|e| format!("{format} {samples:?}: {e}"))?;

            let mut fast = Vec::new();
            let fast = write_samples(
                &mut fast,
                &mut SampleBufs::default(),
                &header,
                &string_maps,
                Record::samples(&record)?,
            )
            .map(|_| fast)
            .map_err(|e| e.kind());

            let mut generic = Vec::new();
            let generic = write_series(
                &mut generic,
                &header,
                &string_maps,
                Record::samples(&record)?,
            )
            .map(|_| generic)
            .map_err(|e| e.kind());

            assert_eq!(fast, generic, "{format} {samples:?}");
        }

        // A common shape takes the text path rather than falling back.
        let record =
            vcf::Record::try_from(&b"sq0\t1\t.\tA\tC\t.\t.\t.\tGT:AD:DP\t0/1:1,2:3\n"[..])?;
        let samples = Record::samples(&record)?;
        let src = samples.as_text().ok_or("no text")?;
        assert!(write_raw_samples(
            &mut Vec::new(),
            &mut SampleBufs::default(),
            &header,
            &string_maps,
            &samples,
            src
        )?);

        Ok(())
    }

    #[test]
    fn test_write_samples_with_empty_sample_falls_back() -> Result<(), Box<dyn std::error::Error>> {
        use vcf::variant::record::samples::{Sample, Series};

        // The samples of a record, but with the given text.
        struct TextSamples<'r>(vcf::record::Samples<'r>, &'r str);

        impl Samples for TextSamples<'_> {
            fn is_empty(&self) -> bool {
                Samples::is_empty(&self.0)
            }

            fn len(&self) -> usize {
                Samples::len(&self.0)
            }

            fn column_names<'a, 'h: 'a>(
                &'a self,
                header: &'h vcf::Header,
            ) -> Box<dyn Iterator<Item = io::Result<&'a str>> + 'a> {
                Samples::column_names(&self.0, header)
            }

            fn select<'a, 'h: 'a>(
                &'a self,
                header: &'h vcf::Header,
                column_name: &str,
            ) -> Option<io::Result<Box<dyn Series + 'a>>> {
                Samples::select(&self.0, header, column_name)
            }

            fn series(&self) -> Box<dyn Iterator<Item = io::Result<Box<dyn Series + '_>>> + '_> {
                Samples::series(&self.0)
            }

            fn iter(&self) -> Box<dyn Iterator<Item = Box<dyn Sample + '_>> + '_> {
                Samples::iter(&self.0)
            }

            fn as_text(&self) -> Option<&str> {
                Some(self.1)
            }
        }

        let header: vcf::Header = "\
##fileformat=VCFv4.5
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1
"
        .parse()?;

        let string_maps = StringMaps::try_from(&header)?;

        let record =
            vcf::Record::try_from(&b"sq0\t1\t.\tA\tC\t.\t.\t.\tGT:DP\t0/1:3\t1/1:5\n"[..])?;

        let mut expected = Vec::new();
        write_series(&mut expected, &header, &string_maps, record.samples())?;

        // An empty sample, which the text path leaves to the generic path, here the record's.
        for text in ["", "\t1/1:5", "0/1:3\t", "0/1:3\t\t1/1:5"] {
            let mut actual = Vec::new();
            write_samples(
                &mut actual,
                &mut SampleBufs::default(),
                &header,
                &string_maps,
                TextSamples(record.samples(), text),
            )?;

            assert_eq!(actual, expected, "{text:?}");
        }

        Ok(())
    }
}
