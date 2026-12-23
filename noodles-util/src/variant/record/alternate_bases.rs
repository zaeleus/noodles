use std::io;

use noodles_bcf as bcf;
use noodles_vcf as vcf;

/// Variant record alternate bases.
pub struct AlternateBases<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::AlternateBases<'a>),
    Bcf(bcf::record::AlternateBases<'a>),
}

impl<'a> AlternateBases<'a> {
    pub(super) fn vcf(alternate_bases: vcf::record::AlternateBases<'a>) -> Self {
        Self(Inner::Vcf(alternate_bases))
    }

    pub(super) fn bcf(alternate_bases: bcf::record::AlternateBases<'a>) -> Self {
        Self(Inner::Bcf(alternate_bases))
    }
}

impl vcf::variant::record::AlternateBases for AlternateBases<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Vcf(bases) => bases.is_empty(),
            Inner::Bcf(bases) => bases.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Vcf(bases) => bases.len(),
            Inner::Bcf(bases) => bases.len(),
        }
    }

    fn iter(&self) -> impl Iterator<Item = io::Result<Option<&str>>> + '_ {
        enum Iter<V, B> {
            Vcf(V),
            Bcf(B),
        }

        impl<'a, V, B> Iterator for Iter<V, B>
        where
            V: Iterator<Item = io::Result<Option<&'a str>>>,
            B: Iterator<Item = io::Result<Option<&'a str>>>,
        {
            type Item = io::Result<Option<&'a str>>;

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
            Inner::Vcf(bases) => Iter::Vcf(bases.iter()),
            Inner::Bcf(bases) => Iter::Bcf(bases.iter()),
        }
    }
}
