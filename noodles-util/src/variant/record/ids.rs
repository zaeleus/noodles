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

    fn iter(&self) -> impl Iterator<Item = &str> + '_ {
        enum Iter<V, B> {
            Vcf(V),
            Bcf(B),
        }

        impl<'a, V, B> Iterator for Iter<V, B>
        where
            V: Iterator<Item = &'a str>,
            B: Iterator<Item = &'a str>,
        {
            type Item = &'a str;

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
            Inner::Vcf(ids) => Iter::Vcf(ids.iter()),
            Inner::Bcf(ids) => Iter::Bcf(ids.iter()),
        }
    }
}
