//! VCF record samples.

mod keys;
mod sample;
pub mod series;

use std::io;

pub use self::{keys::Keys, sample::Sample, series::Series};
use crate::Header;

const DELIMITER: char = '\t';

/// VCF record samples.
#[derive(Debug, Eq, PartialEq)]
pub struct Samples<'r> {
    keys_src: &'r str,
    values_src: &'r str,
}

impl<'r> Samples<'r> {
    pub(super) fn new(keys_src: &'r str, values_src: &'r str) -> Self {
        Self {
            keys_src,
            values_src,
        }
    }

    /// Returns whether there are any samples.
    pub fn is_empty(&self) -> bool {
        self.values_src.is_empty()
    }

    /// Returns the number of samples.
    pub fn len(&self) -> usize {
        self.iter().count()
    }

    /// Returns the keys.
    pub fn keys(&self) -> Keys<'r> {
        Keys::new(self.keys_src)
    }

    /// Returns the sample with the given sample name.
    pub fn get(&self, header: &Header, sample_name: &str) -> Option<Sample<'r>> {
        header
            .sample_names()
            .get_index_of(sample_name)
            .and_then(|i| self.get_index(i))
    }

    /// Returns the sample at the given index.
    pub fn get_index(&self, i: usize) -> Option<Sample<'r>> {
        self.iter().nth(i)
    }

    /// Returns the series with the given column name.
    pub fn select(&'r self, column_name: &str) -> Option<Series<'r>> {
        self.keys()
            .iter()
            .enumerate()
            .find(|(_, key)| *key == column_name)
            .map(|(i, key)| Series::new(key, self, i))
    }

    /// Returns an iterator over series.
    pub fn series(&'r self) -> impl Iterator<Item = Series<'r>> + 'r {
        self.keys()
            .iter()
            .enumerate()
            .map(|(i, key)| Series::new(key, self, i))
    }

    /// Returns an iterator over samples.
    pub fn iter(&self) -> impl Iterator<Item = Sample<'r>> + '_ {
        let src = if self.values_src.is_empty() {
            None
        } else {
            Some(self.values_src)
        };

        src.into_iter()
            .flat_map(|s| s.split(DELIMITER))
            .map(|s| Sample::new(s, self.keys()))
    }
}

impl crate::variant::record::Samples for Samples<'_> {
    fn is_empty(&self) -> bool {
        self.is_empty()
    }

    fn len(&self) -> usize {
        self.len()
    }

    fn column_names<'a, 'h: 'a>(
        &'a self,
        _: &'h Header,
    ) -> Box<dyn Iterator<Item = io::Result<&'a str>> + 'a> {
        Box::new(self.keys().iter().map(Ok))
    }

    fn select<'a, 'h: 'a>(
        &'a self,
        _: &'h Header,
        column_name: &str,
    ) -> Option<io::Result<Box<dyn crate::variant::record::samples::Series + 'a>>> {
        self.select(column_name)
            .map(|series| Box::new(series) as Box<dyn crate::variant::record::samples::Series>)
            .map(Ok)
    }

    fn series(
        &self,
    ) -> Box<
        dyn Iterator<Item = io::Result<Box<dyn crate::variant::record::samples::Series + '_>>> + '_,
    > {
        Box::new(
            self.series()
                .map(|series| Box::new(series) as Box<dyn crate::variant::record::samples::Series>)
                .map(Ok),
        )
    }

    fn as_text(&self) -> Option<&str> {
        Some(self.values_src)
    }

    fn iter(
        &self,
    ) -> Box<dyn Iterator<Item = Box<dyn crate::variant::record::samples::Sample + '_>> + '_> {
        Box::new(
            self.iter()
                .map(|sample| Box::new(sample) as Box<dyn crate::variant::record::samples::Sample>),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_is_empty() {
        assert!(Samples::new("", "").is_empty());
        assert!(!Samples::new("GT:GQ", "0|0:13").is_empty());
    }

    #[test]
    fn test_len() {
        assert_eq!(Samples::new("", "").len(), 0);
        assert_eq!(Samples::new("GT:GQ", "0|0:13").len(), 1);
        assert_eq!(Samples::new(".", ".").len(), 1);
        assert_eq!(Samples::new(".", ".\t.").len(), 2);
    }

    #[test]
    fn test_get() {
        let header = Header::builder()
            .add_sample_name("sample0")
            .add_sample_name("sample1")
            .add_sample_name("sample2")
            .build();

        let samples = Samples::new("GT", "0|0\t1/1\t.");

        let actual = samples.get(&header, "sample0");
        let expected = Sample::new("0|0", samples.keys());
        assert_eq!(actual, Some(expected));

        assert!(samples.get(&header, "sample3").is_none());
    }

    #[test]
    fn test_get_index() {
        let samples = Samples::new("GT", "0|0\t1/1\t.");
        let actual = samples.get_index(0);
        let expected = Sample::new("0|0", samples.keys());
        assert_eq!(actual, Some(expected));

        assert!(samples.get_index(3).is_none());
    }

    #[test]
    fn test_select() {
        use crate::variant::record::samples::keys::key;

        let samples = Samples::new("", "");
        assert!(samples.select(key::CONDITIONAL_GENOTYPE_QUALITY).is_none());

        let samples = Samples::new("GT:GQ", "0|0:13\t.");
        assert!(samples.select(key::CONDITIONAL_GENOTYPE_QUALITY).is_some());
    }

    #[test]
    fn test_iter() {
        let samples = Samples::new("", "");
        assert!(samples.iter().next().is_none());

        let samples = Samples::new("GT:GQ", "");
        assert!(samples.iter().next().is_none());

        let samples = Samples::new("GT:GQ", "0|0:13\t.");
        let actual: Vec<_> = samples.iter().collect();
        let expected = [
            Sample::new("0|0:13", samples.keys()),
            Sample::new(".", samples.keys()),
        ];
        assert_eq!(actual, expected);

        let samples = Samples::new("GT:GQ", "\t0|0:13\t");
        let actual: Vec<_> = samples.iter().collect();
        let expected = [
            Sample::new("", samples.keys()),
            Sample::new("0|0:13", samples.keys()),
            Sample::new("", samples.keys()),
        ];
        assert_eq!(actual, expected);
    }
}
