use std::io;

use super::series::Value;
use crate::{
    Header,
    header::record::value::map::format::{Number, Type},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[doc(hidden)]
pub enum Definition {
    Genotype,
    Value(Number, Type),
}

/// Variant record samples sample.
pub trait Sample {
    /// Returns the value with the given key.
    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        key: &str,
    ) -> Option<io::Result<Option<Value<'a>>>>;

    /// Returns the value at the given index.
    fn get_index<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        i: usize,
    ) -> Option<io::Result<Option<Value<'a>>>>;

    /// Returns an iterator over fields.
    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
    ) -> impl Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>> + 'a;

    #[doc(hidden)]
    fn values_with_definitions<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        _definitions: &'a [Definition],
    ) -> impl Iterator<Item = io::Result<Option<Value<'a>>>> + 'a {
        self.iter(header)
            .map(|result| result.map(|(_, value)| value))
    }
}
