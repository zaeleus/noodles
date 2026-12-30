mod key;
mod values;

use std::{
    io::{self, Write},
    mem,
};

use noodles_vcf::{
    self as vcf,
    header::{
        StringMaps,
        record::value::{Map, map::Format},
    },
    variant::record::{
        Samples,
        samples::{Definition, Layout, Sample, Series, keys},
    },
};

use self::{key::write_key, values::Column};
use crate::record::codec::encoder::string_map::write_string_map_index;

#[derive(Default)]
pub(crate) struct Encoder {
    definitions: Vec<Definition>,
    columns: Vec<(usize, usize, Column)>,
    bufs: Vec<Option<Column>>,
}

impl Encoder {
    pub(crate) fn write_samples<W, S>(
        &mut self,
        writer: &mut W,
        header: &vcf::Header,
        string_maps: &StringMaps,
        samples: S,
    ) -> io::Result<()>
    where
        W: Write,
        S: Samples,
    {
        match samples.layout() {
            Layout::ColumnMajor => self.write_column_major(writer, header, string_maps, samples),
            Layout::RowMajor => self.write_row_major(writer, header, string_maps, samples),
        }
    }

    fn write_column_major<W, S>(
        &mut self,
        writer: &mut W,
        header: &vcf::Header,
        string_maps: &StringMaps,
        samples: S,
    ) -> io::Result<()>
    where
        W: Write,
        S: Samples,
    {
        for result in samples.series() {
            let series = result?;

            let key = series.name(header)?;
            write_key(writer, string_maps.strings(), key)?;

            let (i, _, format) = header.formats().get_full(key).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing FORMAT header record")
            })?;

            let mut col = self.take_column(i, key, format);

            let result = (|| {
                for value in series.iter(header) {
                    let value = value?;
                    col.push(value.as_ref())?;
                }

                col.write(writer)
            })();

            self.set_column(i, col);

            result?;
        }

        Ok(())
    }

    fn write_row_major<W, S>(
        &mut self,
        writer: &mut W,
        header: &vcf::Header,
        string_maps: &StringMaps,
        samples: S,
    ) -> io::Result<()>
    where
        W: Write,
        S: Samples,
    {
        self.drain_columns();
        self.definitions.clear();

        for result in samples.column_names(header) {
            let key = result?;

            let id = string_maps.strings().get_index_of(key).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("key not in string map: {key:?}"),
                )
            })?;

            let (i, _, format) = header.formats().get_full(key).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing FORMAT header record")
            })?;

            let definition = if key == keys::key::GENOTYPE {
                Definition::Genotype
            } else {
                Definition::Value(format.number(), format.ty())
            };

            self.definitions.push(definition);

            let col = self.take_column(i, key, format);
            self.columns.push((id, i, col));
        }

        let column_count = self.columns.len();

        let Self {
            definitions,
            columns,
            ..
        } = self;

        for sample in samples.iter() {
            let mut i = 0;

            for result in sample
                .values_with_definitions(header, definitions)
                .take(column_count)
            {
                let value = result?;
                let (_, _, col) = &mut columns[i];
                col.push(value.as_ref())?;
                i += 1;
            }

            for (_, _, col) in &mut columns[i..] {
                col.push(None)?;
            }
        }

        let mut cols = mem::take(&mut self.columns);

        let result = (|| {
            for (id, _, col) in &cols {
                write_string_map_index(writer, *id)?;
                col.write(writer)?;
            }

            Ok(())
        })();

        for (_, i, col) in cols.drain(..) {
            self.set_column(i, col);
        }

        self.columns = cols;

        result
    }

    fn take_column(&mut self, i: usize, key: &str, format: &Map<Format>) -> Column {
        if let Some(mut col) = self.bufs.get_mut(i).and_then(|col| col.take())
            && col.matches(key, format)
        {
            col.clear();
            col
        } else {
            Column::new(key, format)
        }
    }

    fn set_column(&mut self, i: usize, col: Column) {
        if i >= self.bufs.len() {
            self.bufs.resize_with(i + 1, || None);
        }

        self.bufs[i] = Some(col);
    }

    fn drain_columns(&mut self) {
        for (_, i, col) in self.columns.drain(..) {
            if i >= self.bufs.len() {
                self.bufs.resize_with(i + 1, || None);
            }

            self.bufs[i] = Some(col);
        }
    }
}

#[cfg(test)]
mod tests {
    use noodles_vcf::header::StringMaps;

    use super::*;

    fn write_samples<W, S>(
        writer: &mut W,
        header: &vcf::Header,
        string_maps: &StringMaps,
        samples: S,
    ) -> io::Result<()>
    where
        W: Write,
        S: Samples,
    {
        let mut encoder = Encoder::default();
        encoder.write_samples(writer, header, string_maps, samples)
    }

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
        write_samples(&mut buf, &header, &string_maps, &genotypes)?;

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
}
