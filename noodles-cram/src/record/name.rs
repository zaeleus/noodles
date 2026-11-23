use std::{borrow::Cow, fmt};

use bstr::ByteSlice;

#[derive(Clone, Eq)]
pub(crate) enum Name<'c> {
    Borrowed(&'c [u8]),
    Owned(Box<[u8]>),
}

impl AsRef<[u8]> for Name<'_> {
    fn as_ref(&self) -> &[u8] {
        match self {
            Self::Borrowed(buf) => buf,
            Self::Owned(buf) => buf,
        }
    }
}

impl fmt::Debug for Name<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.as_ref().as_bstr().fmt(f)
    }
}

impl<'c> From<Cow<'c, [u8]>> for Name<'c> {
    fn from(buf: Cow<'c, [u8]>) -> Self {
        match buf {
            Cow::Borrowed(s) => Self::Borrowed(s),
            Cow::Owned(s) => Self::Owned(s.into_boxed_slice()),
        }
    }
}

impl PartialEq for Name<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.as_ref() == other.as_ref()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_eq() {
        let borrowed = Name::from(Cow::from(&b"1"[..]));
        let owned = Name::from(Cow::from(b"1".to_vec()));
        assert_eq!(borrowed, owned);
    }
}
