use std::io;

use noodles_bcf as bcf;
use noodles_vcf as vcf;

/// Variant record reference bases.
pub struct ReferenceBases<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(&'a str),
    Bcf(bcf::record::ReferenceBases<'a>),
}

impl<'a> ReferenceBases<'a> {
    pub(super) fn vcf(reference_bases: &'a str) -> Self {
        Self(Inner::Vcf(reference_bases))
    }

    pub(super) fn bcf(reference_bases: bcf::record::ReferenceBases<'a>) -> Self {
        Self(Inner::Bcf(reference_bases))
    }
}

impl vcf::variant::record::ReferenceBases for ReferenceBases<'_> {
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

    fn iter(&self) -> impl Iterator<Item = io::Result<u8>> + '_ {
        let buf = match &self.0 {
            Inner::Vcf(bases) => bases.as_bytes(),
            Inner::Bcf(bases) => bases.as_ref(),
        };

        buf.iter().copied().map(Ok)
    }
}
