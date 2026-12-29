//! Variant record samples.

mod sample;
mod series;

use std::io;

use noodles_bcf as bcf;
use noodles_vcf::{self as vcf, variant::record::samples::Layout};

pub use self::{sample::Sample, series::Series};

/// Variant record samples.
pub struct Samples<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::Samples<'a>),
    Bcf(bcf::record::Samples<'a>),
}

impl<'a> Samples<'a> {
    pub(super) fn vcf(samples: vcf::record::Samples<'a>) -> Self {
        Self(Inner::Vcf(samples))
    }

    pub(super) fn bcf(samples: bcf::record::Samples<'a>) -> Self {
        Self(Inner::Bcf(samples))
    }
}

impl vcf::variant::record::Samples for Samples<'_> {
    type Series<'a>
        = Series<'a>
    where
        Self: 'a;

    type Sample<'a>
        = Sample<'a>
    where
        Self: 'a;

    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Vcf(samples) => samples.is_empty(),
            Inner::Bcf(samples) => samples.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Vcf(samples) => samples.len(),
            Inner::Bcf(samples) => samples.len(),
        }
    }

    fn column_names<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
    ) -> impl Iterator<Item = io::Result<&'a str>> + 'a {
        match &self.0 {
            Inner::Vcf(samples) => Iter::Vcf(samples.column_names(header)),
            Inner::Bcf(samples) => Iter::Bcf(samples.column_names(header)),
        }
    }

    fn select<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        column_name: &str,
    ) -> Option<io::Result<Self::Series<'a>>> {
        match &self.0 {
            Inner::Vcf(samples) => samples.select(column_name).map(Series::vcf).map(Ok),
            Inner::Bcf(samples) => samples
                .select(header, column_name)
                .map(|result| result.map(Series::bcf)),
        }
    }

    fn series(&self) -> impl Iterator<Item = io::Result<Self::Series<'_>>> + '_ {
        match &self.0 {
            Inner::Vcf(samples) => Iter::Vcf(samples.series().map(Series::vcf).map(Ok)),
            Inner::Bcf(samples) => {
                Iter::Bcf(samples.series().map(|result| result.map(Series::bcf)))
            }
        }
    }

    fn iter(&self) -> impl Iterator<Item = Self::Sample<'_>> + '_ {
        match &self.0 {
            Inner::Vcf(samples) => Iter::Vcf(samples.iter().map(Sample::vcf)),
            Inner::Bcf(samples) => Iter::Bcf(samples.iter().map(Sample::bcf)),
        }
    }

    fn layout(&self) -> Layout {
        match &self.0 {
            Inner::Vcf(samples) => samples.layout(),
            Inner::Bcf(samples) => samples.layout(),
        }
    }
}

enum Iter<V, B> {
    Vcf(V),
    Bcf(B),
}

impl<T, V, B> Iterator for Iter<V, B>
where
    V: Iterator<Item = T>,
    B: Iterator<Item = T>,
{
    type Item = T;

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
