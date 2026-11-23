use std::{borrow::Cow, fmt};

use bstr::ByteSlice;
use lexical_core::FormattedSize;

#[derive(Clone, Eq)]
pub(crate) enum Name<'c> {
    Borrowed(&'c [u8]),
    Owned(Box<[u8]>),
    Inline {
        buf: [u8; u64::FORMATTED_SIZE_DECIMAL],
        len: usize,
    },
}

impl AsRef<[u8]> for Name<'_> {
    fn as_ref(&self) -> &[u8] {
        match self {
            Self::Borrowed(buf) => buf,
            Self::Owned(buf) => buf,
            Self::Inline { buf, len } => &buf[..*len],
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

impl From<u64> for Name<'_> {
    fn from(id: u64) -> Self {
        let mut buf = [0; u64::FORMATTED_SIZE_DECIMAL];
        let s = lexical_core::write(id, &mut buf);
        let len = s.len();
        Self::Inline { buf, len }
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
        let inline = Name::from(1);

        assert_eq!(borrowed, owned);
        assert_eq!(borrowed, inline);
        assert_eq!(owned, inline);
    }
}
