use std::{fmt, io};

use lexical_core::FromLexical;

const SEPARATOR: u8 = b',';

/// Alignment record data field array values.
#[derive(Clone)]
pub struct Values<'a, N>(Inner<'a, N>);

#[derive(Clone)]
enum Inner<'a, N> {
    Slice(&'a [N]),
    String(&'a [u8]),
    Bytes(&'a [u8]),
}

impl<'a, N> Values<'a, N> {
    #[doc(hidden)]
    pub fn string(src: &'a [u8]) -> Self {
        Self(Inner::String(src))
    }

    #[doc(hidden)]
    pub fn bytes(src: &'a [u8]) -> Self {
        Self(Inner::Bytes(src))
    }
}

impl<'a, N> Values<'a, N>
where
    N: private::Number,
{
    /// Returns whether there are any values.
    pub fn is_empty(&self) -> bool {
        match self.0 {
            Inner::Slice(src) => src.is_empty(),
            Inner::String(src) => src.is_empty(),
            Inner::Bytes(src) => src.len() < N::SIZE,
        }
    }

    /// Returns the number of values.
    pub fn len(&self) -> usize {
        match self.0 {
            Inner::Slice(src) => src.len(),
            Inner::String(src) => {
                if src.is_empty() {
                    0
                } else {
                    src.iter().filter(|&&b| b == SEPARATOR).count() + 1
                }
            }
            Inner::Bytes(src) => src.len() / N::SIZE,
        }
    }

    /// Returns an iterator over values.
    pub fn iter(&self) -> impl Iterator<Item = io::Result<N>> + use<'a, N> {
        enum Iter<S, T, B> {
            Slice(S),
            String(T),
            Bytes(B),
        }

        impl<N, S, T, B> Iterator for Iter<S, T, B>
        where
            S: Iterator<Item = io::Result<N>>,
            T: Iterator<Item = io::Result<N>>,
            B: Iterator<Item = io::Result<N>>,
        {
            type Item = io::Result<N>;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    Iter::Slice(iter) => iter.next(),
                    Iter::String(iter) => iter.next(),
                    Iter::Bytes(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    Iter::Slice(iter) => iter.size_hint(),
                    Iter::String(iter) => iter.size_hint(),
                    Iter::Bytes(iter) => iter.size_hint(),
                }
            }
        }

        match self.0 {
            Inner::Slice(src) => Iter::Slice(src.iter().copied().map(Ok)),
            Inner::String(src) => {
                let iter = if src.is_empty() {
                    None
                } else {
                    Some(src.split(|&b| b == SEPARATOR).map(parse_number))
                };

                Iter::String(iter.into_iter().flatten())
            }
            Inner::Bytes(src) => Iter::Bytes(src.chunks(N::SIZE).map(N::from_le_bytes)),
        }
    }

    #[doc(hidden)]
    pub fn as_bytes(&self) -> Option<&'a [u8]> {
        match self.0 {
            Inner::Bytes(src) if src.len().is_multiple_of(N::SIZE) => Some(src),
            _ => None,
        }
    }

    pub(super) fn try_to_vec(&self) -> io::Result<Vec<N>> {
        match self.0 {
            Inner::Slice(src) => Ok(src.to_vec()),
            Inner::String(_) | Inner::Bytes(_) => self.iter().collect(),
        }
    }
}

impl<N> fmt::Debug for Values<'_, N>
where
    N: private::Number + fmt::Debug,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

impl<'a, N> From<&'a [N]> for Values<'a, N> {
    fn from(src: &'a [N]) -> Self {
        Self(Inner::Slice(src))
    }
}

fn parse_number<N>(src: &[u8]) -> io::Result<N>
where
    N: FromLexical,
{
    lexical_core::parse(src).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

mod private {
    use super::*;

    pub trait Number: Copy + FromLexical {
        const SIZE: usize = size_of::<Self>();

        fn from_le_bytes(src: &[u8]) -> io::Result<Self>;
    }

    impl Number for i8 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }

    impl Number for u8 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }

    impl Number for i16 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }

    impl Number for u16 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }

    impl Number for i32 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }

    impl Number for u32 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }

    impl Number for f32 {
        fn from_le_bytes(src: &[u8]) -> io::Result<Self> {
            src.try_into()
                .map(Self::from_le_bytes)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_len() {
        assert_eq!(Values::<'_, u8>::from(&[][..]).len(), 0);
        assert_eq!(Values::<'_, u8>::from(&[8][..]).len(), 1);
        assert_eq!(Values::<'_, u8>::from(&[8, 13][..]).len(), 2);

        assert_eq!(Values::<'_, u8>::string(b"").len(), 0);
        assert_eq!(Values::<'_, u8>::string(b"0").len(), 1);
        assert_eq!(Values::<'_, u8>::string(b"0,0").len(), 2);

        assert_eq!(Values::<'_, i8>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, i8>::bytes(&[0x00]).len(), 1);
        assert_eq!(Values::<'_, i8>::bytes(&[0x00, 0x00]).len(), 2);

        assert_eq!(Values::<'_, u8>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, u8>::bytes(&[0x00]).len(), 1);
        assert_eq!(Values::<'_, u8>::bytes(&[0x00, 0x00]).len(), 2);

        assert_eq!(Values::<'_, i16>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, i16>::bytes(&[0x00, 0x00]).len(), 1);
        assert_eq!(Values::<'_, i16>::bytes(&[0x00, 0x00, 0x00, 0x00]).len(), 2);

        assert_eq!(Values::<'_, u16>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, u16>::bytes(&[0x00, 0x00]).len(), 1);
        assert_eq!(Values::<'_, u16>::bytes(&[0x00, 0x00, 0x00, 0x00]).len(), 2);

        assert_eq!(Values::<'_, i32>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, i32>::bytes(&[0x00, 0x00, 0x00, 0x00]).len(), 1);
        assert_eq!(
            Values::<'_, i32>::bytes(&[0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00]).len(),
            2
        );

        assert_eq!(Values::<'_, u32>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, u32>::bytes(&[0x00, 0x00, 0x00, 0x00]).len(), 1);
        assert_eq!(
            Values::<'_, u32>::bytes(&[0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00]).len(),
            2
        );

        assert_eq!(Values::<'_, f32>::bytes(&[]).len(), 0);
        assert_eq!(Values::<'_, f32>::bytes(&[0x00, 0x00, 0x00, 0x00]).len(), 1);
        assert_eq!(
            Values::<'_, f32>::bytes(&[0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00]).len(),
            2
        );
    }

    #[test]
    fn test_iter() -> io::Result<()> {
        let mut iter = Values::<'_, u8>::from(&[][..]).iter();
        assert!(iter.next().is_none());

        let iter = Values::<'_, u8>::from(&[5, 8][..]).iter();
        assert_eq!(iter.collect::<io::Result<Vec<_>>>()?, [5, 8]);

        let iter = Values::<'_, u8>::string(b"5,8").iter();
        assert_eq!(iter.collect::<io::Result<Vec<_>>>()?, [5, 8]);

        let iter = Values::<'_, u8>::bytes(&[0x05, 0x08]).iter();
        assert_eq!(iter.collect::<io::Result<Vec<_>>>()?, [5, 8]);

        Ok(())
    }
}
