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

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<Option<&str>>> + '_> {
        match &self.0 {
            Inner::Vcf(bases) => bases.iter(),
            Inner::Bcf(bases) => bases.iter(),
        }
    }
}
