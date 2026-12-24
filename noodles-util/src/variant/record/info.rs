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
    ) -> impl Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>> + 'a {
        enum Iter<V, B> {
            Vcf(V),
            Bcf(B),
        }

        impl<'a, V, B> Iterator for Iter<V, B>
        where
            V: Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>>,
            B: Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>>,
        {
            type Item = io::Result<(&'a str, Option<Value<'a>>)>;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    Self::Vcf(iter) => iter.next(),
                    Self::Bcf(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    Self::Vcf(iter) => iter.size_hint(),
                    Self::Bcf(iter) => iter.size_hint(),
                }
            }
        }

        match &self.0 {
            Inner::Vcf(info) => Iter::Vcf(vcf::variant::record::Info::iter(info, header)),
            Inner::Bcf(info) => Iter::Bcf(vcf::variant::record::Info::iter(info, header)),
        }
    }
}
