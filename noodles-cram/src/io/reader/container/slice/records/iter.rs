use std::{iter::FusedIterator, slice};

use super::Record;
use crate::{
    io::reader::container::slice::ReferenceSequences,
    record::{Feature, data::field::Value},
};
use noodles_sam::alignment::record::data::field::Tag;

pub struct Iter<'a, 'c> {
    pub(super) records: slice::Iter<'a, Record<'c>>,
    pub(super) reference_sequences: &'a ReferenceSequences<'c>,
    pub(super) data: &'a [(Tag, Value<'c>)],
    pub(super) features: &'a [Feature<'c>],
}

impl<'a, 'c> Iterator for Iter<'a, 'c> {
    type Item = crate::Record<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        self.records
            .next()
            .map(|r| r.as_record(self.reference_sequences, self.data, self.features))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.records.size_hint()
    }
}

impl ExactSizeIterator for Iter<'_, '_> {}

impl FusedIterator for Iter<'_, '_> {}
