use std::io;

use noodles_vcf::{self as vcf, variant::record::samples::series::Value};

use super::{Samples, Series};

/// A BCF record sample.
pub struct Sample<'r> {
    samples: &'r Samples<'r>,
    i: usize,
}

impl<'r> Sample<'r> {
    pub(super) fn new(samples: &'r Samples<'r>, i: usize) -> Self {
        Self { samples, i }
    }
}

impl vcf::variant::record::samples::Sample for Sample<'_> {
    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        key: &str,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        for result in self.iter(header) {
            match result {
                Ok((k, v)) => {
                    if k == key {
                        return Some(Ok(v));
                    }
                }
                Err(e) => return Some(Err(e)),
            }
        }

        None
    }

    fn get_index<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        i: usize,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        self.iter(header)
            .nth(i)
            .map(|result| result.map(|(_, value)| value))
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
    ) -> Box<dyn Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>> + 'a> {
        let i = self.i;

        let read_value = move |series: Series<'a>| {
            let name = series.name(header)?;

            let value = series
                .get(header, i)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing value"))?
                .transpose()?;

            Ok((name, value))
        };

        match self.samples.cached_series() {
            Some(series) => Box::new(series.map(read_value)),
            // Reads the headers again to report the error.
            None => Box::new(
                self.samples
                    .series()
                    .map(move |result| result.and_then(read_value)),
            ),
        }
    }
}

#[cfg(test)]
mod tests {
    use noodles_vcf::{
        header::{
            StringMaps,
            record::value::{
                Map,
                map::format::{Number, Type},
            },
        },
        variant::record::samples::Sample as _,
    };

    use super::*;

    #[test]
    fn test_iter() -> io::Result<()> {
        fn format() -> Map<vcf::header::record::value::map::Format> {
            Map::builder()
                .set_number(Number::Count(1))
                .set_type(Type::Integer)
                .set_description("")
                .build()
                .unwrap()
        }

        let mut header = vcf::Header::builder()
            .add_format("A", format())
            .add_format("B", format())
            .build();

        *header.string_maps_mut() = StringMaps::try_from(&header).unwrap();

        let id = |name| {
            let i = header.string_maps().strings().get_index_of(name).unwrap();
            u8::try_from(i).unwrap()
        };

        let src = [
            0x11,
            id("A"),
            0x11,
            0x05,
            0x08, // A: [Some(5), Some(8)]
            0x11,
            id("B"),
            0x11,
            0x0d,
            0x80, // B: [Some(13), None]
        ];

        let samples = Samples::new(&src, 2, 2);

        // The second pass reads the cached series layout.
        for _ in 0..2 {
            let actual = samples
                .iter()
                .map(|sample| {
                    sample
                        .iter(&header)
                        .map(|result| {
                            result.map(|(name, value)| match value {
                                Some(Value::Integer(n)) => (String::from(name), Some(n)),
                                None => (String::from(name), None),
                                _ => panic!(),
                            })
                        })
                        .collect::<io::Result<Vec<_>>>()
                })
                .collect::<io::Result<Vec<_>>>()?;

            assert_eq!(
                actual,
                [
                    vec![(String::from("A"), Some(5)), (String::from("B"), Some(13))],
                    vec![(String::from("A"), Some(8)), (String::from("B"), None)],
                ]
            );
        }

        Ok(())
    }

    #[test]
    fn test_iter_with_invalid_string_map_index() {
        let header = vcf::Header::default();
        let src = [0x17, b'n']; // a string, not a string map index
        let samples = Samples::new(&src, 1, 1);
        let sample = samples.get_index(0).unwrap();

        assert!(matches!(
            sample.iter(&header).next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));
    }
}
