use std::io;

use noodles_bam as bam;
use noodles_sam::{self as sam, alignment::record::cigar::Op};

/// Alignment record CIGAR operations.
pub struct Cigar<'a>(Inner<'a>);

enum Inner<'a> {
    Sam(sam::record::Cigar<'a>),
    Bam(bam::record::Cigar<'a>),
    Cram(&'a sam::alignment::record_buf::Cigar),
}

impl<'a> Cigar<'a> {
    pub(super) fn sam(cigar: sam::record::Cigar<'a>) -> Self {
        Self(Inner::Sam(cigar))
    }

    pub(super) fn bam(cigar: bam::record::Cigar<'a>) -> Self {
        Self(Inner::Bam(cigar))
    }

    pub(super) fn cram(cigar: &'a sam::alignment::record_buf::Cigar) -> Self {
        Self(Inner::Cram(cigar))
    }
}

impl sam::alignment::record::Cigar for Cigar<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Sam(cigar) => cigar.is_empty(),
            Inner::Bam(cigar) => cigar.is_empty(),
            Inner::Cram(cigar) => cigar.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Sam(cigar) => cigar.len(),
            Inner::Bam(cigar) => cigar.len(),
            Inner::Cram(cigar) => cigar.len(),
        }
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<Op>> + '_> {
        match &self.0 {
            Inner::Sam(cigar) => sam::alignment::record::Cigar::iter(cigar),
            Inner::Bam(cigar) => sam::alignment::record::Cigar::iter(cigar),
            Inner::Cram(cigar) => sam::alignment::record::Cigar::iter(cigar),
        }
    }

    fn encoding(&self) -> Option<sam::alignment::record::cigar::Encoding<'_>> {
        match &self.0 {
            Inner::Sam(cigar) => sam::alignment::record::Cigar::encoding(cigar),
            Inner::Bam(cigar) => sam::alignment::record::Cigar::encoding(cigar),
            Inner::Cram(cigar) => sam::alignment::record::Cigar::encoding(cigar),
        }
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<Op>) -> io::Result<()> {
        match &self.0 {
            Inner::Sam(cigar) => sam::alignment::record::Cigar::try_clone_into_vec(cigar, dst),
            Inner::Bam(cigar) => sam::alignment::record::Cigar::try_clone_into_vec(cigar, dst),
            Inner::Cram(cigar) => sam::alignment::record::Cigar::try_clone_into_vec(cigar, dst),
        }
    }
}
