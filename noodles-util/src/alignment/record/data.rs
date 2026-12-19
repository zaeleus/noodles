use std::io;

use noodles_bam as bam;
use noodles_sam::{
    self as sam,
    alignment::record::data::field::{Tag, Value},
};

/// Alignment record data.
pub struct Data<'a>(Inner<'a>);

enum Inner<'a> {
    Sam(sam::record::Data<'a>),
    Bam(bam::record::Data<'a>),
    Cram(&'a sam::alignment::record_buf::Data),
}

impl<'a> Data<'a> {
    pub(super) fn sam(data: sam::record::Data<'a>) -> Self {
        Self(Inner::Sam(data))
    }

    pub(super) fn bam(data: bam::record::Data<'a>) -> Self {
        Self(Inner::Bam(data))
    }

    pub(super) fn cram(data: &'a sam::alignment::record_buf::Data) -> Self {
        Self(Inner::Cram(data))
    }
}

impl<'r> sam::alignment::record::Data<'r> for Data<'r> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Sam(data) => data.is_empty(),
            Inner::Bam(data) => data.is_empty(),
            Inner::Cram(data) => data.is_empty(),
        }
    }

    fn get(&self, tag: &Tag) -> Option<io::Result<Value<'r>>> {
        match &self.0 {
            Inner::Sam(data) => sam::alignment::record::Data::get(data, tag),
            Inner::Bam(data) => sam::alignment::record::Data::get(data, tag),
            Inner::Cram(data) => sam::alignment::record::Data::get(data, tag),
        }
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r> {
        match &self.0 {
            Inner::Sam(data) => sam::alignment::record::Data::iter(data),
            Inner::Bam(data) => sam::alignment::record::Data::iter(data),
            Inner::Cram(data) => sam::alignment::record::Data::iter(data),
        }
    }

    fn encoding(&self) -> Option<sam::alignment::record::data::Encoding<'_>> {
        match &self.0 {
            Inner::Sam(data) => sam::alignment::record::Data::encoding(data),
            Inner::Bam(data) => sam::alignment::record::Data::encoding(data),
            Inner::Cram(data) => sam::alignment::record::Data::encoding(data),
        }
    }

    fn try_clone_into_vec(
        &self,
        dst: &mut Vec<(Tag, sam::alignment::record_buf::data::field::Value)>,
    ) -> io::Result<()> {
        match &self.0 {
            Inner::Sam(data) => sam::alignment::record::Data::try_clone_into_vec(data, dst),
            Inner::Bam(data) => sam::alignment::record::Data::try_clone_into_vec(data, dst),
            Inner::Cram(data) => sam::alignment::record::Data::try_clone_into_vec(data, dst),
        }
    }
}
