//! Variant record.

mod alternate_bases;
mod filters;
mod ids;
mod info;
mod reference_bases;
pub mod samples;

use std::io;

use noodles_bcf as bcf;
use noodles_core::Position;
use noodles_vcf as vcf;

pub use self::{
    alternate_bases::AlternateBases, filters::Filters, ids::Ids, info::Info,
    reference_bases::ReferenceBases, samples::Samples,
};

/// A variant record.
#[derive(Clone, Debug)]
pub enum Record {
    /// A VCF record.
    Vcf(vcf::Record),
    /// A BCF record.
    Bcf(bcf::Record),
}

impl vcf::variant::Record for Record {
    type Ids<'a> = Ids<'a>;
    type ReferenceBases<'a> = ReferenceBases<'a>;
    type AlternateBases<'a> = AlternateBases<'a>;
    type Filters<'a> = Filters<'a>;
    type Info<'a> = Info<'a>;
    type Samples<'a> = Samples<'a>;

    fn reference_sequence_name<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
    ) -> io::Result<&'a str> {
        match self {
            Self::Vcf(record) => vcf::variant::Record::reference_sequence_name(record, header),
            Self::Bcf(record) => vcf::variant::Record::reference_sequence_name(record, header),
        }
    }

    fn variant_start(&self) -> Option<io::Result<Position>> {
        match self {
            Record::Vcf(record) => vcf::variant::Record::variant_start(record),
            Record::Bcf(record) => vcf::variant::Record::variant_start(record),
        }
    }

    fn ids(&self) -> Self::Ids<'_> {
        match self {
            Record::Vcf(record) => Ids::vcf(record.ids()),
            Record::Bcf(record) => Ids::bcf(record.ids()),
        }
    }

    fn reference_bases(&self) -> Self::ReferenceBases<'_> {
        match self {
            Self::Vcf(record) => ReferenceBases::vcf(record.reference_bases()),
            Self::Bcf(record) => ReferenceBases::bcf(record.reference_bases()),
        }
    }

    fn alternate_bases(&self) -> Self::AlternateBases<'_> {
        match self {
            Self::Vcf(record) => AlternateBases::vcf(record.alternate_bases()),
            Self::Bcf(record) => AlternateBases::bcf(record.alternate_bases()),
        }
    }

    fn quality_score(&self) -> Option<io::Result<f32>> {
        match self {
            Record::Vcf(record) => vcf::variant::Record::quality_score(record),
            Record::Bcf(record) => vcf::variant::Record::quality_score(record),
        }
    }

    fn filters(&self) -> Self::Filters<'_> {
        match self {
            Self::Vcf(record) => Filters::vcf(record.filters()),
            Self::Bcf(record) => Filters::bcf(record.filters()),
        }
    }

    fn info(&self) -> Self::Info<'_> {
        match self {
            Self::Vcf(record) => Info::vcf(record.info()),
            Self::Bcf(record) => Info::bcf(record.info()),
        }
    }

    fn samples(&self) -> io::Result<Self::Samples<'_>> {
        match self {
            Self::Vcf(record) => Ok(Samples::vcf(record.samples())),
            Self::Bcf(record) => record.samples().map(Samples::bcf),
        }
    }
}

impl Default for Record {
    fn default() -> Self {
        Self::Vcf(vcf::Record::default())
    }
}
