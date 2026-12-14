use std::{io, iter};

use super::{Keys, series::value::parse_value};
use crate::{Header, variant::record::samples::series::Value};

const DELIMITER: char = ':';
const MISSING: &str = ".";

/// A VCF record samples sample.
#[derive(Debug, Eq, PartialEq)]
pub struct Sample<'s> {
    src: &'s str,
    keys: Keys<'s>,
}

impl<'s> Sample<'s> {
    pub(super) fn new(src: &'s str, keys: Keys<'s>) -> Self {
        Self { src, keys }
    }

    /// Returns the value at the given index.
    pub fn get_index<'h: 's>(
        &self,
        header: &'h Header,
        i: usize,
    ) -> Option<Option<io::Result<Value<'s>>>> {
        self.get_index_with(i, |key, s| parse_value(s, header, key))
    }

    /// Returns the value at the given index as [`Self::get_index`] does, parsing it with `parse`,
    /// which is given the key and the raw value.
    pub(super) fn get_index_with<F>(
        &self,
        i: usize,
        parse: F,
    ) -> Option<Option<io::Result<Value<'s>>>>
    where
        F: FnOnce(&str, &'s str) -> io::Result<Option<Value<'s>>>,
    {
        if self.src.is_empty() {
            Some(Some(Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty sample",
            ))))
        } else if self.src == MISSING {
            None
        } else if let Some(key) = self.keys.iter().nth(i) {
            // Fields before `i` are skipped without being parsed.
            let s = self.src.split(DELIMITER).nth(i)?;
            Some(parse(key, s).transpose())
        } else {
            let key_count = self.keys.iter().count();
            let value_count = self.src.split(DELIMITER).count();

            if i == key_count && value_count > key_count {
                Some(Some(Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unexpected value",
                ))))
            } else {
                None
            }
        }
    }

    /// Returns an iterator over values.
    pub fn values<'h: 's>(
        &self,
        header: &'h Header,
    ) -> impl Iterator<Item = Option<io::Result<Value<'s>>>> + '_ {
        self.iter(header)
            .map(|result| result.map(|(_, value)| value).transpose())
    }

    /// Returns an iterator over fields.
    pub fn iter<'h: 's>(
        &self,
        header: &'h Header,
    ) -> Box<dyn Iterator<Item = io::Result<(&str, Option<Value<'s>>)>> + '_> {
        if self.src.is_empty() {
            Box::new(iter::once(Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty field",
            ))))
        } else if self.src == MISSING {
            Box::new(iter::empty())
        } else {
            let mut keys = self.keys.iter();
            let mut values = self.src.split(DELIMITER);
            let mut has_unexpected_value = false;

            Box::new(iter::from_fn(move || {
                if has_unexpected_value {
                    return None;
                }

                match (keys.next(), values.next()) {
                    (Some(key), Some(s)) => {
                        Some(parse_value(s, header, key).map(|value| (key, value)))
                    }
                    (None, Some(_)) => {
                        has_unexpected_value = true;

                        Some(Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "unexpected value",
                        )))
                    }
                    _ => None,
                }
            }))
        }
    }
}

impl AsRef<str> for Sample<'_> {
    fn as_ref(&self) -> &str {
        self.src
    }
}

impl crate::variant::record::samples::Sample for Sample<'_> {
    fn get<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        key: &str,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        for result in self.iter(header) {
            match result {
                Ok((k, v)) => {
                    if k == key {
                        return Some(Ok(v));
                    }
                }
                Err(e) => return Some(Err(e)),
            }
        }

        None
    }

    fn get_index<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
        i: usize,
    ) -> Option<io::Result<Option<Value<'a>>>> {
        self.get_index(header, i).map(|v| v.transpose())
    }

    fn iter<'a, 'h: 'a>(
        &'a self,
        header: &'h Header,
    ) -> Box<dyn Iterator<Item = io::Result<(&'a str, Option<Value<'a>>)>> + 'a> {
        Box::new(self.iter(header))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_get_index() {
        let header = Header::default();
        let keys = Keys::new("GT:GQ");
        let sample = Sample::new("0|0:.", keys);

        assert!(matches!(
            sample.get_index(&header, 0),
            Some(Some(Ok(Value::Genotype(_))))
        ));
        assert!(matches!(sample.get_index(&header, 1), Some(None)));
        assert!(sample.get_index(&header, 2).is_none());
    }

    #[test]
    fn test_get_index_matches_values() {
        fn summarize(value: Option<Option<io::Result<Value<'_>>>>) -> String {
            match value {
                None => String::from("none"),
                Some(None) => String::from("missing"),
                Some(Some(Ok(v))) => format!("{v:?}"),
                Some(Some(Err(e))) => format!("error: {e}"),
            }
        }

        let header = Header::default();

        for keys in ["GT", "GT:GQ", "GT:GQ:DP:AD", "GQ:GT"] {
            for src in [
                "0|0",
                "0|0:.",
                "0|0:7",
                "0|0:7:3:1,2",
                "0|0:7:3:1,2:9",
                "0|0:x:3",
                ".",
                "",
                "0|0::3",
                "0|0:7:3:1,2:9:10",
                ":",
            ] {
                let sample = Sample::new(src, Keys::new(keys));

                for i in 0..7 {
                    let expected = if src.is_empty() {
                        summarize(Some(Some(Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "empty sample",
                        )))))
                    } else {
                        summarize(sample.values(&header).nth(i))
                    };

                    assert_eq!(
                        summarize(sample.get_index(&header, i)),
                        expected,
                        "keys={keys} src={src} i={i}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_get_index_with_empty_src() {
        let header = Header::default();
        let keys = Keys::new("GT:GQ");
        let sample = Sample::new("", keys);

        assert!(matches!(
            sample.get_index(&header, 0),
            Some(Some(Err(e))) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(matches!(
            sample.get_index(&header, 1),
            Some(Some(Err(e))) if e.kind() == io::ErrorKind::InvalidData
        ));
    }

    #[test]
    fn test_values() {
        let header = Header::default();

        let keys = Keys::new("GT:GQ");
        let sample = Sample::new("0|0:.", keys);
        let mut iter = sample.values(&header);

        assert!(matches!(iter.next(), Some(Some(Ok(Value::Genotype(_))))));
        assert!(matches!(iter.next(), Some(None)));
        assert!(iter.next().is_none());
    }

    #[test]
    fn test_iter() {
        let header = Header::default();

        let keys = Keys::new("GT:GQ");
        let sample = Sample::new("0|0:.", keys);
        let mut iter = sample.iter(&header);

        assert!(matches!(
            iter.next(),
            Some(Ok(("GT", Some(Value::Genotype(_)))))
        ));

        assert!(matches!(iter.next(), Some(Ok(("GQ", None)))));

        assert!(iter.next().is_none());
    }

    #[test]
    fn test_iter_with_missing_field() {
        let header = Header::default();

        let keys = Keys::new("GT:GQ");
        let sample = Sample::new(".", keys);
        let mut iter = sample.iter(&header);

        assert!(iter.next().is_none());
    }

    #[test]
    fn test_iter_with_empty_src() {
        let header = Header::default();

        let keys = Keys::new("GT:GQ");
        let sample = Sample::new("", keys);
        let mut iter = sample.iter(&header);

        assert!(matches!(
            iter.next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));
    }

    #[test]
    fn test_iter_with_unexpected_value() {
        let header = Header::default();

        let keys = Keys::new("GT");
        let sample = Sample::new("0|0:13", keys);
        let mut iter = sample.iter(&header);

        assert!(matches!(
            iter.next(),
            Some(Ok(("GT", Some(Value::Genotype(_)))))
        ));

        assert!(matches!(
            iter.next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));

        assert!(iter.next().is_none());
    }
}
