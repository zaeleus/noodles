use std::{borrow::Cow, marker::PhantomData};

const OFFSET: usize = 5;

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

    pub(super) fn as_bytes(&self) -> &[u8] {
        &self.src[OFFSET..]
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
