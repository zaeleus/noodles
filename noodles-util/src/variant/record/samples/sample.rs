use std::io;

use noodles_bcf as bcf;
use noodles_vcf::{self as vcf, variant::record::samples::series::Value};

use super::Iter;

/// A variant record samples sample.
pub struct Sample<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::samples::Sample<'a>),
    Bcf(bcf::record::samples::Sample<'a>),
}

impl<'a> Sample<'a> {
    pub(super) fn vcf(sample: vcf::record::samples::Sample<'a>) -> Self {
        Self(Inner::Vcf(sample))
    }

    pub(super) fn bcf(sample: bcf::record::samples::Sample<'a>) -> Self {
        Self(Inner::Bcf(sample))
    }
}

impl vcf::variant::record::samples::Sample for Sample<'_> {
    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        key: &str,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        match &self.0 {
            Inner::Vcf(sample) => sample.get(header, key),
            Inner::Bcf(sample) => sample.get(header, key),
        }
    }

    fn get_index<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        i: usize,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        match &self.0 {
            Inner::Vcf(sample) => {
                vcf::variant::record::samples::Sample::get_index(sample, header, i)
            }
            Inner::Bcf(sample) => sample.get_index(header, i),
        }
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
    ) -> impl Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>> + 'a {
        match &self.0 {
            Inner::Vcf(sample) => {
                Iter::Vcf(vcf::variant::record::samples::Sample::iter(sample, header))
            }
            Inner::Bcf(sample) => Iter::Bcf(sample.iter(header)),
        }
    }
}
