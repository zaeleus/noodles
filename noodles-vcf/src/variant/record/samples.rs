//! Variant record samples.

pub mod keys;
mod sample;
pub mod series;

use std::io;

#[doc(hidden)]
pub use self::sample::Definition;
pub use self::{sample::Sample, series::Series};
use crate::Header;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[doc(hidden)]
pub enum Layout {
    ColumnMajor,
    RowMajor,
}

#[allow(clippy::tabs_in_doc_comments)]
/// Variant record samples.
///
/// Variant record samples are described similarly to a data frame: rows and columns are samples
/// and series, respectively.
///
/// Take, for example, the following samples in a VCF record.
///
/// ```text
/// FORMAT	sample1	sample2	sample3
/// GT:GQ:DP	0|0:21:1	1|0:34:2	1/1:55:5
/// ```
///
/// This trait provides an interface over this data as a table.
///
/// ```text
///           GT     GQ    DP
///         +-----+-----+-----+
/// sample1 | 0|0 |  21 |   1 |
/// sample2 | 1|0 |  34 |   2 |
/// sample3 | 1/1 |  55 |   5 |
///         +-----+-----+-----+
/// ```
///
/// A sample contains the values of a row (e.g., sample1 = ["0|0", 21, 1]); and a column, the
/// values of a series (e.g., GT = ["0|0", "1|0", "1/1"]).
pub trait Samples {
    /// The series type.
    type Series<'a>: Series
    where
        Self: 'a;

    /// The sample type.
    type Sample<'a>: Sample
    where
        Self: 'a;

    /// Returns whether there are any samples.
    fn is_empty(&self) -> bool;

    /// Returns the number of samples.
    fn len(&self) -> usize;

    /// Returns the column names.
    fn column_names<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
    ) -> impl Iterator<Item = io::Result<&'a str>> + 'a;

    /// Returns the series with the given column name.
    fn select<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        column_name: &str,
    ) -> Option<io::Result<Self::Series<'a>>>;

    /// Returns an iterator over series.
    fn series(&self) -> impl Iterator<Item = io::Result<Self::Series<'_>>> + '_;

    /// Returns an iterator over samples.
    fn iter(&self) -> impl Iterator<Item = Self::Sample<'_>> + '_;

    #[doc(hidden)]
    fn layout(&self) -> Layout {
        Layout::ColumnMajor
    }
}
