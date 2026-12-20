//! Variant record samples genotype value.

mod bytes;
mod phasing;
mod string;

use std::{fmt, io};

pub use self::phasing::Phasing;
use crate::{header::FileFormat, variant::record_buf::samples::sample::value::genotype::Allele};

/// A variant record samples genotype value.
#[derive(Clone, Copy)]
pub struct Genotype<'a>(Inner<'a>);

#[derive(Clone, Copy)]
enum Inner<'a> {
    Slice(&'a [Allele]),
    String(&'a str),
    Int8(FileFormat, &'a [u8]),
    Int16(FileFormat, &'a [u8]),
    Int32(FileFormat, &'a [u8]),
}

impl<'a> Genotype<'a> {
    #[doc(hidden)]
    pub fn string(src: &'a str) -> Self {
        Self(Inner::String(src))
    }

    #[doc(hidden)]
    pub fn int8(file_format: FileFormat, src: &'a [u8]) -> Self {
        Self(Inner::Int8(file_format, src))
    }

    #[doc(hidden)]
    pub fn int16(file_format: FileFormat, src: &'a [u8]) -> Self {
        Self(Inner::Int16(file_format, src))
    }

    #[doc(hidden)]
    pub fn int32(file_format: FileFormat, src: &'a [u8]) -> Self {
        Self(Inner::Int32(file_format, src))
    }

    /// Returns an iterator over allele position-phasing pairs.
    pub fn iter(&self) -> impl Iterator<Item = io::Result<(Option<usize>, Phasing)>> + use<'a> {
        enum Iter<S, T, B1, B2, B4> {
            Slice(S),
            String(T),
            Int8(B1),
            Int16(B2),
            Int32(B4),
        }

        impl<S, T, B1, B2, B4> Iterator for Iter<S, T, B1, B2, B4>
        where
            S: Iterator<Item = io::Result<(Option<usize>, Phasing)>>,
            T: Iterator<Item = io::Result<(Option<usize>, Phasing)>>,
            B1: Iterator<Item = io::Result<(Option<usize>, Phasing)>>,
            B2: Iterator<Item = io::Result<(Option<usize>, Phasing)>>,
            B4: Iterator<Item = io::Result<(Option<usize>, Phasing)>>,
        {
            type Item = io::Result<(Option<usize>, Phasing)>;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    Self::Slice(iter) => iter.next(),
                    Self::String(iter) => iter.next(),
                    Self::Int8(iter) => iter.next(),
                    Self::Int16(iter) => iter.next(),
                    Self::Int32(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    Self::Slice(iter) => iter.size_hint(),
                    Self::String(iter) => iter.size_hint(),
                    Self::Int8(iter) => iter.size_hint(),
                    Self::Int16(iter) => iter.size_hint(),
                    Self::Int32(iter) => iter.size_hint(),
                }
            }
        }

        match self.0 {
            Inner::Slice(src) => Iter::Slice(
                src.iter()
                    .map(|allele| Ok((allele.position(), allele.phasing()))),
            ),
            Inner::String(src) => Iter::String(string::Iter::new(src)),
            Inner::Int8(file_format, src) => Iter::Int8(bytes::iter::<1>(file_format, src)),
            Inner::Int16(file_format, src) => Iter::Int16(bytes::iter::<2>(file_format, src)),
            Inner::Int32(file_format, src) => Iter::Int32(bytes::iter::<4>(file_format, src)),
        }
    }

    pub(crate) fn try_to_vec(&self) -> io::Result<Vec<Allele>> {
        match self.0 {
            Inner::Slice(src) => Ok(src.to_vec()),
            Inner::String(_) | Inner::Int8(..) | Inner::Int16(..) | Inner::Int32(..) => self
                .iter()
                .map(|result| result.map(|(position, phasing)| Allele::new(position, phasing)))
                .collect(),
        }
    }
}

impl fmt::Debug for Genotype<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

impl<'a> From<&'a [Allele]> for Genotype<'a> {
    fn from(src: &'a [Allele]) -> Self {
        Self(Inner::Slice(src))
    }
}
