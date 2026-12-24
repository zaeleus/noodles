use std::io;

use noodles_bcf as bcf;
use noodles_vcf as vcf;

/// Variant record filters.
pub struct Filters<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::Filters<'a>),
    Bcf(bcf::record::Filters<'a>),
}

impl<'a> Filters<'a> {
    pub(super) fn vcf(filters: vcf::record::Filters<'a>) -> Self {
        Self(Inner::Vcf(filters))
    }

    pub(super) fn bcf(filters: bcf::record::Filters<'a>) -> Self {
        Self(Inner::Bcf(filters))
    }
}

impl vcf::variant::record::Filters for Filters<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Vcf(filters) => filters.is_empty(),
            Inner::Bcf(filters) => filters.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Vcf(filters) => filters.len(),
            Inner::Bcf(filters) => filters.len(),
        }
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h noodles_vcf::Header,
    ) -> impl Iterator<Item = io::Result<&'a str>> + 'a {
        enum Iter<V, B> {
            Vcf(V),
            Bcf(B),
        }

        impl<'a, V, B> Iterator for Iter<V, B>
        where
            V: Iterator<Item = io::Result<&'a str>>,
            B: Iterator<Item = io::Result<&'a str>>,
        {
            type Item = io::Result<&'a str>;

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
            Inner::Vcf(filters) => Iter::Vcf(filters.iter(header)),
            Inner::Bcf(filters) => Iter::Bcf(filters.iter(header)),
        }
    }
}
