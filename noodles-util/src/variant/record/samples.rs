use std::io;

use noodles_bcf as bcf;
use noodles_vcf as vcf;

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
    ) -> Box<dyn Iterator<Item = io::Result<&'a str>> + 'a> {
        match &self.0 {
            Inner::Vcf(samples) => samples.column_names(header),
            Inner::Bcf(samples) => samples.column_names(header),
        }
    }

    fn select<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
        column_name: &str,
    ) -> Option<io::Result<Box<dyn vcf::variant::record::samples::Series + 'a>>> {
        match &self.0 {
            Inner::Vcf(samples) => {
                vcf::variant::record::Samples::select(samples, header, column_name)
            }
            Inner::Bcf(samples) => {
                vcf::variant::record::Samples::select(samples, header, column_name)
            }
        }
    }

    fn series(
        &self,
    ) -> Box<
        dyn Iterator<Item = io::Result<Box<dyn vcf::variant::record::samples::Series + '_>>> + '_,
    > {
        match &self.0 {
            Inner::Vcf(samples) => vcf::variant::record::Samples::series(samples),
            Inner::Bcf(samples) => vcf::variant::record::Samples::series(samples),
        }
    }

    fn iter(
        &self,
    ) -> Box<dyn Iterator<Item = Box<dyn vcf::variant::record::samples::Sample + '_>> + '_> {
        match &self.0 {
            Inner::Vcf(samples) => vcf::variant::record::Samples::iter(samples),
            Inner::Bcf(samples) => vcf::variant::record::Samples::iter(samples),
        }
    }
}
