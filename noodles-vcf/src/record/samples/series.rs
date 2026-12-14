//! VCF record samples series.

pub mod value;

use std::{cell::OnceCell, io};

use super::Samples;
use crate::{Header, variant::record::samples::series::Value};

/// VCF record samples series.
pub struct Series<'r> {
    name: &'r str,
    samples: &'r Samples<'r>,
    i: usize,
}

impl<'r> Series<'r> {
    pub(super) fn new(name: &'r str, samples: &'r Samples<'r>, i: usize) -> Self {
        Self { name, samples, i }
    }
}

impl crate::variant::record::samples::Series for Series<'_> {
    fn name<'a, 'h: 'a>(&'a self, _: &'h Header) -> io::Result<&'a str> {
        Ok(self.name)
    }

    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        i: usize,
    ) -> Option<Option<io::Result<Value<'a>>>> {
        let sample = self.samples.iter().nth(i)?;
        sample.get_index(header, self.i).or(Some(None))
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
    ) -> Box<dyn Iterator<Item = io::Result<Option<Value<'a>>>> + 'a> {
        // Every sample shares the keys, so look up the key's (Number, Type) once per series.
        let ty = OnceCell::new();

        Box::new(self.samples.iter().map(move |sample| {
            match sample.get_index_with(self.i, |key, s| {
                value::parse_value_as(s, key, || {
                    *ty.get_or_init(|| value::value_type(header, key))
                })
            }) {
                Some(value) => value.transpose(),
                None => Ok(None),
            }
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::record::{samples::Series as _, samples::keys::key};

    #[test]
    fn test_name() {
        let header = Header::default();

        let samples = Samples::new("GT:GQ", "0|0:13\t0/1:8");
        let series = Series::new(key::CONDITIONAL_GENOTYPE_QUALITY, &samples, 1);

        assert!(matches!(
            series.name(&header),
            Ok(name) if name == key::CONDITIONAL_GENOTYPE_QUALITY
        ));
    }

    #[test]
    fn test_get() {
        let header = Header::default();

        let samples = Samples::new("GT:GQ", "0|0:13\t0/1:8\t1|1\t.");
        let series = Series::new(key::CONDITIONAL_GENOTYPE_QUALITY, &samples, 1);

        assert!(matches!(
            series.get(&header, 0),
            Some(Some(Ok(Value::Integer(13))))
        ));

        assert!(matches!(
            series.get(&header, 1),
            Some(Some(Ok(Value::Integer(8))))
        ));

        assert!(matches!(series.get(&header, 2), Some(None)));
        assert!(matches!(series.get(&header, 3), Some(None)));

        assert!(series.get(&header, 4).is_none());
    }
}
