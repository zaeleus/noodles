use std::{borrow::Cow, io};

use memchr::{memchr, memchr_iter};

use crate::io::reader::record_buf::value::percent_decode;

const DELIMITER: u8 = b',';
const MISSING: &str = ".";

pub(super) fn count(s: &str) -> usize {
    if s.is_empty() {
        0
    } else {
        memchr_iter(DELIMITER, s.as_bytes()).count() + 1
    }
}

pub(super) fn int_iter(src: &str) -> impl Iterator<Item = io::Result<Option<i32>>> {
    split(src, |s| {
        s.parse()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

pub(super) fn float_iter(src: &str) -> impl Iterator<Item = io::Result<Option<f32>>> {
    split(src, |s| {
        s.parse()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

pub(super) fn char_iter(src: &str) -> impl Iterator<Item = io::Result<Option<char>>> {
    split(src, parse_char)
}

pub(super) fn string_iter(src: &str) -> impl Iterator<Item = io::Result<Option<Cow<'_, str>>>> {
    split(src, parse_string)
}

fn split<'a, T, F>(src: &'a str, f: F) -> Split<'a, F>
where
    F: FnMut(&'a str) -> io::Result<T>,
{
    let src = if src.is_empty() { None } else { Some(src) };

    Split { src, f }
}

struct Split<'a, F> {
    src: Option<&'a str>,
    f: F,
}

impl<'a, T, F> Iterator for Split<'a, F>
where
    F: FnMut(&'a str) -> io::Result<T>,
{
    type Item = io::Result<Option<T>>;

    fn next(&mut self) -> Option<Self::Item> {
        let src = self.src?;

        let s = match memchr(DELIMITER, src.as_bytes()) {
            Some(i) => {
                let (buf, rest) = src.split_at(i);
                self.src = Some(&rest[1..]);
                buf
            }
            None => {
                self.src = None;
                src
            }
        };

        let result = match s {
            MISSING => Ok(None),
            "" => Err(io::Error::new(io::ErrorKind::InvalidData, "empty value")),
            _ => (self.f)(s).map(Some),
        };

        Some(result)
    }
}

fn parse_char(src: &str) -> io::Result<char> {
    let s = percent_decode(src).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    let mut chars = s.chars();

    if let Some(c) = chars.next()
        && chars.next().is_none()
    {
        return Ok(c);
    }

    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        "invalid character",
    ))
}

fn parse_string(src: &str) -> io::Result<Cow<'_, str>> {
    percent_decode(src).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}
