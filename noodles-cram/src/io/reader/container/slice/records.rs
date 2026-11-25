pub(super) mod record;

use std::{iter::FusedIterator, slice};

use noodles_sam::alignment::record::data::field::Tag;

pub(super) use self::record::Record;
use super::ReferenceSequences;
use crate::record::{Feature, data::field::Value};

/// Records in a slice.
#[derive(Debug)]
pub struct Records<'c> {
    pub(super) records: Vec<Record<'c>>,
    pub(super) reference_sequences: ReferenceSequences<'c>,
    pub(super) data: Vec<(Tag, Value<'c>)>,
    pub(super) features: Vec<Feature<'c>>,
}

impl<'c> Records<'c> {
    /// Returns the number of records in the slice.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Returns whether the slice has records.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Returns an iterator over records in the slice.
    pub fn iter(&self) -> Iter<'_, 'c> {
        Iter {
            records: self.records.iter(),
            reference_sequences: &self.reference_sequences,
            data: &self.data,
            features: &self.features,
        }
    }
}

impl<'a, 'c> IntoIterator for &'a Records<'c> {
    type Item = crate::Record<'a>;
    type IntoIter = Iter<'a, 'c>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

pub struct Iter<'a, 'c> {
    records: slice::Iter<'a, Record<'c>>,
    reference_sequences: &'a ReferenceSequences<'c>,
    data: &'a [(Tag, Value<'c>)],
    features: &'a [Feature<'c>],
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
