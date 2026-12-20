use std::marker::PhantomData;

use crate::record::codec::value::{Float, Int8, Int16, Int32};

pub(crate) struct Values<'a, N> {
    src: &'a [u8],
    _marker: PhantomData<N>,
}

impl<'a, N> Values<'a, N> {
    pub(crate) fn new(src: &'a [u8]) -> Self {
        Self {
            src,
            _marker: PhantomData,
        }
    }

    pub(crate) fn as_bytes(&self) -> &'a [u8] {
        self.src
    }
}

impl<N> AsRef<[u8]> for Values<'_, N> {
    fn as_ref(&self) -> &[u8] {
        self.src
    }
}

impl<'a> Values<'a, i8> {
    pub(crate) fn iter(&self) -> impl Iterator<Item = Int8> + use<'a> {
        self.src.iter().map(|&n| Int8::from(n as i8))
    }
}

impl<'a> Values<'a, i16> {
    pub(crate) fn iter(&self) -> impl Iterator<Item = Int16> + use<'a> {
        let (chunks, []) = self.src.as_chunks() else {
            panic!();
        };

        chunks.iter().map(|chunk| {
            let n = i16::from_le_bytes(*chunk);
            Int16::from(n)
        })
    }
}

impl<'a> Values<'a, i32> {
    pub(crate) fn iter(&self) -> impl Iterator<Item = Int32> + use<'a> {
        let (chunks, []) = self.src.as_chunks() else {
            panic!();
        };

        chunks.iter().map(|chunk| {
            let n = i32::from_le_bytes(*chunk);
            Int32::from(n)
        })
    }
}

impl<'a> Values<'a, f32> {
    pub(crate) fn iter(&self) -> impl Iterator<Item = Float> + use<'a> {
        let (chunks, []) = self.src.as_chunks() else {
            panic!();
        };

        chunks.iter().map(|chunk| {
            let n = f32::from_le_bytes(*chunk);
            Float::from(n)
        })
    }
}
