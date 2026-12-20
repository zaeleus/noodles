mod bytes;
mod string;

use std::{borrow::Cow, fmt, io};

/// Variant record array values.
pub struct Values<'a, N>(private::Inner<'a, N>);

impl<N> Clone for Values<'_, N> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<N> Copy for Values<'_, N> {}

impl<'a, N> Values<'a, N> {
    #[doc(hidden)]
    pub fn string(src: &'a str) -> Self {
        Self(private::Inner::String(src))
    }
}

impl<'a> Values<'a, i32> {
    #[doc(hidden)]
    pub fn int8(src: &'a [u8]) -> Self {
        Self(private::Inner::Int8(src))
    }

    #[doc(hidden)]
    pub fn int16(src: &'a [u8]) -> Self {
        Self(private::Inner::Int16(src))
    }

    #[doc(hidden)]
    pub fn int32(src: &'a [u8]) -> Self {
        Self(private::Inner::Int32(src))
    }
}

impl<'a> Values<'a, f32> {
    #[doc(hidden)]
    pub fn float(src: &'a [u8]) -> Self {
        Self(private::Inner::Float(src))
    }
}

impl<'a, N> Values<'a, N>
where
    N: private::Value<'a>,
{
    /// Returns whether there are any values.
    pub fn is_empty(&self) -> bool {
        N::is_empty(self.0)
    }

    /// Returns the number of values.
    pub fn len(&self) -> usize {
        N::len(self.0)
    }

    /// Returns an iterator over values.
    pub fn iter(&self) -> impl Iterator<Item = io::Result<Option<N>>> + use<'a, N> {
        N::iter(self.0)
    }

    pub(crate) fn try_to_vec(&self) -> io::Result<Vec<Option<N::Output>>> {
        N::try_to_vec(self.0)
    }
}

impl<'a, N> fmt::Debug for Values<'a, N>
where
    N: private::Value<'a> + fmt::Debug,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

impl<'a, N> From<&'a [Option<N>]> for Values<'a, N> {
    fn from(src: &'a [Option<N>]) -> Self {
        Self(private::Inner::Slice(src))
    }
}

impl<'a> From<&'a [Option<String>]> for Values<'a, Cow<'a, str>> {
    fn from(src: &'a [Option<String>]) -> Self {
        Self(private::Inner::StringSlice(src))
    }
}

mod private {
    use super::*;

    pub enum Inner<'a, N> {
        Slice(&'a [Option<N>]),
        StringSlice(&'a [Option<String>]),
        String(&'a str),
        Int8(&'a [u8]),
        Int16(&'a [u8]),
        Int32(&'a [u8]),
        Float(&'a [u8]),
    }

    impl<N> Clone for Inner<'_, N> {
        fn clone(&self) -> Self {
            *self
        }
    }

    impl<N> Copy for Inner<'_, N> {}

    pub trait Value<'a>: Sized {
        type Output;

        fn is_empty(inner: Inner<'a, Self>) -> bool;
        fn len(inner: Inner<'a, Self>) -> usize;
        fn iter(
            inner: Inner<'a, Self>,
        ) -> impl Iterator<Item = io::Result<Option<Self>>> + use<'a, Self>;
        fn try_to_vec(inner: Inner<'a, Self>) -> io::Result<Vec<Option<Self::Output>>>;
    }

    impl<'a> Value<'a> for i32 {
        type Output = Self;

        fn is_empty(inner: Inner<'a, Self>) -> bool {
            match inner {
                Inner::Slice(src) => src.is_empty(),
                Inner::String(src) => src.is_empty(),
                Inner::Int8(src) => bytes::int_iter::<1>(src).next().is_none(),
                Inner::Int16(src) => bytes::int_iter::<2>(src).next().is_none(),
                Inner::Int32(src) => bytes::int_iter::<4>(src).next().is_none(),
                Inner::StringSlice(_) | Inner::Float(_) => unreachable!(),
            }
        }

        fn len(inner: Inner<'a, Self>) -> usize {
            match inner {
                Inner::Slice(src) => src.len(),
                Inner::String(src) => string::count(src),
                Inner::Int8(src) => bytes::int_iter::<1>(src).count(),
                Inner::Int16(src) => bytes::int_iter::<2>(src).count(),
                Inner::Int32(src) => bytes::int_iter::<4>(src).count(),
                Inner::StringSlice(_) | Inner::Float(_) => unreachable!(),
            }
        }

        fn iter(
            inner: Inner<'a, Self>,
        ) -> impl Iterator<Item = io::Result<Option<Self>>> + use<'a> {
            enum Iter<S, T, B1, B2, B4> {
                Slice(S),
                String(T),
                Int8(B1),
                Int16(B2),
                Int32(B4),
            }

            impl<S, T, B1, B2, B4> Iterator for Iter<S, T, B1, B2, B4>
            where
                S: Iterator<Item = io::Result<Option<i32>>>,
                T: Iterator<Item = io::Result<Option<i32>>>,
                B1: Iterator<Item = io::Result<Option<i32>>>,
                B2: Iterator<Item = io::Result<Option<i32>>>,
                B4: Iterator<Item = io::Result<Option<i32>>>,
            {
                type Item = io::Result<Option<i32>>;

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

            match inner {
                Inner::Slice(src) => Iter::Slice(src.iter().copied().map(Ok)),
                Inner::String(src) => Iter::String(string::int_iter(src)),
                Inner::Int8(src) => Iter::Int8(bytes::int_iter::<1>(src)),
                Inner::Int16(src) => Iter::Int16(bytes::int_iter::<2>(src)),
                Inner::Int32(src) => Iter::Int32(bytes::int_iter::<4>(src)),
                Inner::StringSlice(_) | Inner::Float(_) => unreachable!(),
            }
        }

        fn try_to_vec(inner: Inner<'a, Self>) -> io::Result<Vec<Option<Self::Output>>> {
            match inner {
                Inner::Slice(src) => Ok(src.to_vec()),
                Inner::String(_) | Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) => {
                    Self::iter(inner).collect()
                }
                Inner::StringSlice(_) | Inner::Float(_) => unreachable!(),
            }
        }
    }

    impl<'a> Value<'a> for f32 {
        type Output = Self;

        fn is_empty(inner: Inner<'a, Self>) -> bool {
            match inner {
                Inner::Slice(src) => src.is_empty(),
                Inner::String(src) => src.is_empty(),
                Inner::Float(src) => bytes::float_iter(src).next().is_none(),
                Inner::StringSlice(_) | Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) => {
                    unreachable!()
                }
            }
        }

        fn len(inner: Inner<'a, Self>) -> usize {
            match inner {
                Inner::Slice(src) => src.len(),
                Inner::String(src) => string::count(src),
                Inner::Float(src) => bytes::float_iter(src).count(),
                Inner::StringSlice(_) | Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) => {
                    unreachable!()
                }
            }
        }

        fn iter(
            inner: Inner<'a, Self>,
        ) -> impl Iterator<Item = io::Result<Option<Self>>> + use<'a> {
            enum Iter<S, T, B> {
                Slice(S),
                String(T),
                Float(B),
            }

            impl<S, T, B> Iterator for Iter<S, T, B>
            where
                S: Iterator<Item = io::Result<Option<f32>>>,
                T: Iterator<Item = io::Result<Option<f32>>>,
                B: Iterator<Item = io::Result<Option<f32>>>,
            {
                type Item = io::Result<Option<f32>>;

                fn next(&mut self) -> Option<Self::Item> {
                    match self {
                        Iter::Slice(iter) => iter.next(),
                        Iter::String(iter) => iter.next(),
                        Iter::Float(iter) => iter.next(),
                    }
                }

                fn size_hint(&self) -> (usize, Option<usize>) {
                    match self {
                        Iter::Slice(iter) => iter.size_hint(),
                        Iter::String(iter) => iter.size_hint(),
                        Iter::Float(iter) => iter.size_hint(),
                    }
                }
            }

            match inner {
                Inner::Slice(src) => Iter::Slice(src.iter().copied().map(Ok)),
                Inner::String(src) => Iter::String(string::float_iter(src)),
                Inner::Float(src) => Iter::Float(bytes::float_iter(src)),
                Inner::StringSlice(_) | Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) => {
                    unreachable!()
                }
            }
        }

        fn try_to_vec(inner: Inner<'a, Self>) -> io::Result<Vec<Option<Self::Output>>> {
            match inner {
                Inner::Slice(src) => Ok(src.to_vec()),
                Inner::String(_) | Inner::Float(_) => Self::iter(inner).collect(),
                Inner::StringSlice(_) | Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) => {
                    unreachable!()
                }
            }
        }
    }

    impl<'a> Value<'a> for char {
        type Output = Self;

        fn is_empty(inner: Inner<'a, Self>) -> bool {
            match inner {
                Inner::Slice(src) => src.is_empty(),
                Inner::String(src) => src.is_empty(),
                Inner::StringSlice(_)
                | Inner::Int8(_)
                | Inner::Int16(_)
                | Inner::Int32(_)
                | Inner::Float(_) => unreachable!(),
            }
        }

        fn len(inner: Inner<'a, Self>) -> usize {
            match inner {
                Inner::Slice(src) => src.len(),
                Inner::String(src) => string::count(src),
                Inner::StringSlice(_)
                | Inner::Int8(_)
                | Inner::Int16(_)
                | Inner::Int32(_)
                | Inner::Float(_) => unreachable!(),
            }
        }

        fn iter(
            inner: Inner<'a, Self>,
        ) -> impl Iterator<Item = io::Result<Option<Self>>> + use<'a> {
            enum Iter<S, T> {
                Slice(S),
                String(T),
            }

            impl<S, T> Iterator for Iter<S, T>
            where
                S: Iterator<Item = io::Result<Option<char>>>,
                T: Iterator<Item = io::Result<Option<char>>>,
            {
                type Item = io::Result<Option<char>>;

                fn next(&mut self) -> Option<Self::Item> {
                    match self {
                        Self::Slice(iter) => iter.next(),
                        Self::String(iter) => iter.next(),
                    }
                }

                fn size_hint(&self) -> (usize, Option<usize>) {
                    match self {
                        Self::Slice(iter) => iter.size_hint(),
                        Self::String(iter) => iter.size_hint(),
                    }
                }
            }

            match inner {
                Inner::Slice(src) => Iter::Slice(src.iter().copied().map(Ok)),
                Inner::String(src) => Iter::String(string::char_iter(src)),
                Inner::StringSlice(_)
                | Inner::Int8(_)
                | Inner::Int16(_)
                | Inner::Int32(_)
                | Inner::Float(_) => unreachable!(),
            }
        }

        fn try_to_vec(inner: Inner<'a, Self>) -> io::Result<Vec<Option<Self::Output>>> {
            match inner {
                Inner::Slice(src) => Ok(src.to_vec()),
                Inner::String(_) => Self::iter(inner).collect(),
                Inner::StringSlice(_)
                | Inner::Int8(_)
                | Inner::Int16(_)
                | Inner::Int32(_)
                | Inner::Float(_) => unreachable!(),
            }
        }
    }

    impl<'a> Value<'a> for Cow<'a, str> {
        type Output = String;

        fn is_empty(inner: Inner<'a, Self>) -> bool {
            match inner {
                Inner::Slice(src) => src.is_empty(),
                Inner::StringSlice(src) => src.is_empty(),
                Inner::String(src) => src.is_empty(),
                Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) | Inner::Float(_) => {
                    unreachable!()
                }
            }
        }

        fn len(inner: Inner<'a, Self>) -> usize {
            match inner {
                Inner::Slice(src) => src.len(),
                Inner::StringSlice(src) => src.len(),
                Inner::String(src) => string::count(src),
                Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) | Inner::Float(_) => {
                    unreachable!()
                }
            }
        }

        fn iter(
            inner: Inner<'a, Self>,
        ) -> impl Iterator<Item = io::Result<Option<Self>>> + use<'a> {
            enum Iter<S, U, T> {
                Slice(S),
                StringSlice(U),
                String(T),
            }

            impl<'a, S, U, T> Iterator for Iter<S, U, T>
            where
                S: Iterator<Item = io::Result<Option<Cow<'a, str>>>>,
                U: Iterator<Item = io::Result<Option<Cow<'a, str>>>>,
                T: Iterator<Item = io::Result<Option<Cow<'a, str>>>>,
            {
                type Item = io::Result<Option<Cow<'a, str>>>;

                fn next(&mut self) -> Option<Self::Item> {
                    match self {
                        Self::Slice(iter) => iter.next(),
                        Self::StringSlice(iter) => iter.next(),
                        Self::String(iter) => iter.next(),
                    }
                }

                fn size_hint(&self) -> (usize, Option<usize>) {
                    match self {
                        Self::Slice(iter) => iter.size_hint(),
                        Self::StringSlice(iter) => iter.size_hint(),
                        Self::String(iter) => iter.size_hint(),
                    }
                }
            }

            match inner {
                Inner::Slice(src) => {
                    Iter::Slice(src.iter().map(|s| Ok(s.as_deref().map(Cow::from))))
                }
                Inner::StringSlice(src) => {
                    Iter::StringSlice(src.iter().map(|s| Ok(s.as_deref().map(Cow::from))))
                }
                Inner::String(src) => Iter::String(string::string_iter(src)),
                Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) | Inner::Float(_) => {
                    unreachable!()
                }
            }
        }

        fn try_to_vec(inner: Inner<'a, Self>) -> io::Result<Vec<Option<Self::Output>>> {
            match inner {
                Inner::Slice(src) => {
                    Ok(src.iter().map(|s| s.as_deref().map(String::from)).collect())
                }
                Inner::StringSlice(src) => Ok(src.to_vec()),
                Inner::String(src) => string::string_iter(src)
                    .map(|result| result.map(|value| value.map(String::from)))
                    .collect(),
                Inner::Int8(_) | Inner::Int16(_) | Inner::Int32(_) | Inner::Float(_) => {
                    unreachable!()
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_integer_values() -> io::Result<()> {
        let values = Values::<'_, i32>::string("");
        assert!(values.is_empty());
        assert_eq!(values.len(), 0);
        assert!(values.iter().next().is_none());

        let values = Values::<'_, i32>::string("8,13,.");
        assert!(!values.is_empty());
        assert_eq!(values.len(), 3);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(8), Some(13), None]
        );

        let values = Values::<'_, i32>::string(",");
        assert_eq!(values.len(), 2);
        assert!(matches!(
            values.iter().next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));

        let values = Values::from(&[Some(8), Some(13), None][..]);
        assert_eq!(values.len(), 3);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(8), Some(13), None]
        );

        let values = Values::int8(&[0x08, 0x80, 0x81, 0x0d]);
        assert_eq!(values.len(), 2);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(8), None]
        );

        let values = Values::int8(&[0x81]);
        assert!(values.is_empty());
        assert_eq!(values.len(), 0);

        let values = Values::int16(&[0x08, 0x00, 0x00, 0x80, 0x01, 0x80]);
        assert_eq!(values.len(), 2);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(8), None]
        );

        let values = Values::int32(&[0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80]);
        assert_eq!(values.len(), 2);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(8), None]
        );

        let values = Values::int16(&[0x08]);
        assert!(matches!(
            values.iter().collect::<io::Result<Vec<_>>>(),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_float_values() -> io::Result<()> {
        let values = Values::<'_, f32>::string("");
        assert!(values.is_empty());
        assert_eq!(values.len(), 0);
        assert!(values.iter().next().is_none());

        let values = Values::<'_, f32>::string("8.0,13.0,.");
        assert_eq!(values.len(), 3);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(8.0), Some(13.0), None]
        );

        let values = Values::<'_, f32>::string(",");
        assert_eq!(values.len(), 2);
        assert!(matches!(
            values.iter().next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));

        let values = Values::float(&[
            0x00, 0x00, 0x00, 0x00, // 0.0
            0x01, 0x00, 0x80, 0x7f, // Missing
            0x02, 0x00, 0x80, 0x7f, // EndOfVector
        ]);
        assert_eq!(values.len(), 2);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(0.0), None]
        );

        let values = Values::float(&[0x00]);
        assert!(matches!(
            values.iter().collect::<io::Result<Vec<_>>>(),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_character_values() -> io::Result<()> {
        let values = Values::<'_, char>::string("");
        assert!(values.is_empty());
        assert_eq!(values.len(), 0);
        assert!(values.iter().next().is_none());

        let values = Values::<'_, char>::string("n,%3B,.");
        assert_eq!(values.len(), 3);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some('n'), Some(';'), None]
        );

        let values = Values::<'_, char>::string(",");
        assert_eq!(values.len(), 2);
        assert!(matches!(
            values.iter().next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_string_values() -> io::Result<()> {
        let values = Values::<'_, Cow<'_, str>>::string("");
        assert!(values.is_empty());
        assert_eq!(values.len(), 0);
        assert!(values.iter().next().is_none());

        let values = Values::<'_, Cow<'_, str>>::string("n,d%3Bl,.");
        assert_eq!(values.len(), 3);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(Cow::from("n")), Some(Cow::from("d;l")), None]
        );

        let values = Values::<'_, Cow<'_, str>>::string(",");
        assert_eq!(values.len(), 2);
        assert!(matches!(
            values.iter().next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));

        let src = [Some(String::from("n")), None];
        let values = Values::from(&src[..]);
        assert_eq!(values.len(), 2);
        assert_eq!(
            values.iter().collect::<io::Result<Vec<_>>>()?,
            [Some(Cow::from("n")), None]
        );

        Ok(())
    }
}
