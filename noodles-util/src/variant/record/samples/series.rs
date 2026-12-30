use std::io;

use noodles_bcf as bcf;
use noodles_vcf::{
    self as vcf,
    variant::record::samples::{Definition, series::Value},
};

use super::Iter;

/// A variant record samples series.
pub struct Series<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::samples::Series<'a>),
    Bcf(bcf::record::samples::Series<'a>),
}

impl<'a> Series<'a> {
    pub(super) fn vcf(series: vcf::record::samples::Series<'a>) -> Self {
        Self(Inner::Vcf(series))
    }

    pub(super) fn bcf(series: bcf::record::samples::Series<'a>) -> Self {
        Self(Inner::Bcf(series))
    }
}

impl vcf::variant::record::samples::Series for Series<'_> {
    fn name<'a, 'h: 'a>(&'a self, header: &'h vcf::Header) -> io::Result<&'a str> {
        match &self.0 {
            Inner::Vcf(series) => series.name(header),
            Inner::Bcf(series) => series.name(header),
        }
    }

    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        i: usize,
    ) -> Option<Option<io::Result<Value<'a>>>> {
        match &self.0 {
            Inner::Vcf(series) => series.get(header, i),
            Inner::Bcf(series) => series.get(header, i),
        }
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
    ) -> impl Iterator<Item = io::Result<Option<Value<'a>>>> + 'a {
        match &self.0 {
            Inner::Vcf(series) => Iter::Vcf(series.iter(header)),
            Inner::Bcf(series) => Iter::Bcf(series.iter(header)),
        }
    }

    fn get_with_definition<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        definition: Definition,
        i: usize,
    ) -> Option<Option<io::Result<Value<'a>>>> {
        match &self.0 {
            Inner::Vcf(series) => series.get_with_definition(header, definition, i),
            Inner::Bcf(series) => series.get_with_definition(header, definition, i),
        }
    }
}
