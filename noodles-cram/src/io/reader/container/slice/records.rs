mod iter;
pub(super) mod record;

use noodles_sam::{self as sam, alignment::record::data::field::Tag};

use self::iter::Iter;
pub(super) use self::record::Record;
use super::ReferenceSequences;
use crate::{
    container::compression_header::preservation_map::SubstitutionMatrix,
    record::{Feature, data::field::Value},
};

/// Records in a slice.
#[derive(Debug)]
pub struct Records<'c> {
    pub(super) records: Vec<Record<'c>>,
    pub(super) header: &'c sam::Header,
    pub(super) reference_sequences: ReferenceSequences<'c>,
    pub(super) substitution_matrix: &'c SubstitutionMatrix,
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
            header: self.header,
            reference_sequences: &self.reference_sequences,
            substitution_matrix: self.substitution_matrix,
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
