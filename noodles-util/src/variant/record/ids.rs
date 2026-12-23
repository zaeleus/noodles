use noodles_bcf as bcf;
use noodles_vcf as vcf;

/// Variant record IDs.
pub struct Ids<'a>(Inner<'a>);

enum Inner<'a> {
    Vcf(vcf::record::Ids<'a>),
    Bcf(bcf::record::Ids<'a>),
}

impl<'a> Ids<'a> {
    pub(super) fn vcf(ids: vcf::record::Ids<'a>) -> Self {
        Self(Inner::Vcf(ids))
    }

    pub(super) fn bcf(ids: bcf::record::Ids<'a>) -> Self {
        Self(Inner::Bcf(ids))
    }
}

impl vcf::variant::record::Ids for Ids<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Vcf(ids) => ids.is_empty(),
            Inner::Bcf(ids) => ids.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Vcf(ids) => ids.len(),
            Inner::Bcf(ids) => ids.len(),
        }
    }

    fn iter(&self) -> Box<dyn Iterator<Item = &str> + '_> {
        match &self.0 {
            Inner::Vcf(ids) => ids.iter(),
            Inner::Bcf(ids) => ids.iter(),
        }
    }
}
