use std::{borrow::Cow, io, marker::PhantomData};

use noodles_sam as sam;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Values<'c, N> {
    src: Cow<'c, [u8]>,
    len: usize,
    _marker: PhantomData<N>,
}

impl<'c, N> Values<'c, N> {
    pub(crate) fn new(src: Cow<'c, [u8]>, len: usize) -> Self {
        Self {
            src,
            len,
            _marker: PhantomData,
        }
    }
}

const OFFSET: usize = 5;

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, i8> for &'c Values<'c, i8> {
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<i8>> + '_> {
        Box::new(self.src[OFFSET..].iter().copied().map(|n| n as i8).map(Ok))
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, u8> for &'c Values<'c, u8> {
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        Box::new(self.src[OFFSET..].iter().copied().map(Ok))
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, i16>
    for &'c Values<'c, i16>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<i16>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| i16::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, u16>
    for &'c Values<'c, u16>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u16>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| u16::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, i32>
    for &'c Values<'c, i32>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<i32>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| i32::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, u32>
    for &'c Values<'c, u32>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u32>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| u32::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, f32>
    for &'c Values<'c, f32>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<f32>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| f32::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl From<&Values<'_, i8>> for Vec<i8> {
    fn from(values: &Values<'_, i8>) -> Self {
        values.src[OFFSET..].iter().map(|&n| n as i8).collect()
    }
}

impl From<&Values<'_, u8>> for Vec<u8> {
    fn from(values: &Values<'_, u8>) -> Self {
        values.src[OFFSET..].to_vec()
    }
}

impl From<&Values<'_, i16>> for Vec<i16> {
    fn from(values: &Values<'_, i16>) -> Self {
        let (chunks, []) = values.src[OFFSET..].as_chunks() else {
            panic!();
        };

        chunks
            .iter()
            .map(|chunk| i16::from_le_bytes(*chunk))
            .collect()
    }
}

impl From<&Values<'_, u16>> for Vec<u16> {
    fn from(values: &Values<'_, u16>) -> Self {
        let (chunks, []) = values.src[OFFSET..].as_chunks() else {
            panic!();
        };

        chunks
            .iter()
            .map(|chunk| u16::from_le_bytes(*chunk))
            .collect()
    }
}

impl From<&Values<'_, i32>> for Vec<i32> {
    fn from(values: &Values<'_, i32>) -> Self {
        let (chunks, []) = values.src[OFFSET..].as_chunks() else {
            panic!();
        };

        chunks
            .iter()
            .map(|chunk| i32::from_le_bytes(*chunk))
            .collect()
    }
}

impl From<&Values<'_, u32>> for Vec<u32> {
    fn from(values: &Values<'_, u32>) -> Self {
        let (chunks, []) = values.src[OFFSET..].as_chunks() else {
            panic!();
        };

        chunks
            .iter()
            .map(|chunk| u32::from_le_bytes(*chunk))
            .collect()
    }
}

impl From<&Values<'_, f32>> for Vec<f32> {
    fn from(values: &Values<'_, f32>) -> Self {
        let (chunks, []) = values.src[OFFSET..].as_chunks() else {
            panic!();
        };

        chunks
            .iter()
            .map(|chunk| f32::from_le_bytes(*chunk))
            .collect()
    }
}
