use std::io;

use noodles_bcf as bcf;
use noodles_vcf::{self as vcf, variant::record::info::field::Value};

/// Variant record info fields.
pub struct Info<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::Info<'a>),
    Bcf(bcf::record::Info<'a>),
}

impl<'a> Info<'a> {
    pub(super) fn vcf(info: vcf::record::Info<'a>) -> Self {
        Self(Inner::Vcf(info))
    }

    pub(super) fn bcf(info: bcf::record::Info<'a>) -> Self {
        Self(Inner::Bcf(info))
    }
}

impl vcf::variant::record::Info for Info<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Vcf(info) => info.is_empty(),
            Inner::Bcf(info) => info.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Vcf(info) => info.len(),
            Inner::Bcf(info) => info.len(),
        }
    }

    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h noodles_vcf::Header,
        key: &str,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        match &self.0 {
            Inner::Vcf(info) => info.get(header, key),
            Inner::Bcf(info) => info.get(header, key),
        }
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h noodles_vcf::Header,
    ) -> Box<dyn Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>> + 'a> {
        match &self.0 {
            Inner::Vcf(info) => vcf::variant::record::Info::iter(info, header),
            Inner::Bcf(info) => vcf::variant::record::Info::iter(info, header),
        }
    }
}
