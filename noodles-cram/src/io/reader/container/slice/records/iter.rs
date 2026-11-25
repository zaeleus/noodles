use std::{iter::FusedIterator, slice};

use noodles_sam::{self as sam, alignment::record::data::field::Tag};

use super::Record;
use crate::{
    container::compression_header::preservation_map::SubstitutionMatrix,
    io::reader::container::slice::ReferenceSequences,
    record::{Feature, data::field::Value},
};

pub struct Iter<'a, 'c> {
    pub(super) records: slice::Iter<'a, Record<'c>>,
    pub(super) header: &'a sam::Header,
    pub(super) reference_sequences: &'a ReferenceSequences<'c>,
    pub(super) substitution_matrix: &'a SubstitutionMatrix,
    pub(super) data: &'a [(Tag, Value<'c>)],
    pub(super) features: &'a [Feature<'c>],
}

impl<'a, 'c> Iterator for Iter<'a, 'c> {
    type Item = crate::Record<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        self.records.next().map(|r| {
            r.as_record(
                self.header,
                self.reference_sequences,
                self.substitution_matrix,
                self.data,
                self.features,
            )
        })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.records.size_hint()
    }
}

impl ExactSizeIterator for Iter<'_, '_> {}

impl FusedIterator for Iter<'_, '_> {}
