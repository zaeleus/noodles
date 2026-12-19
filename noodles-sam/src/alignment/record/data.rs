//! Alignment record data.

pub mod field;

use std::io;

use self::field::{Tag, Value};
use crate::alignment::record_buf::data::field::Value as ValueBuf;

#[doc(hidden)]
pub enum Encoding<'a> {
    TypedMapEncoded(&'a [u8]),
}

/// Alignment record data.
pub trait Data<'r> {
    /// Returns whether there are any fields.
    fn is_empty(&self) -> bool;

    /// Returns the value for the given tag.
    fn get(&self, tag: &Tag) -> Option<io::Result<Value<'r>>>;

    /// Returns an iterator over fields.
    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r>;

    #[doc(hidden)]
    fn encoding(&self) -> Option<Encoding<'_>> {
        None
    }

    #[doc(hidden)]
    fn try_clone_into_vec(&self, dst: &mut Vec<(Tag, ValueBuf)>) -> io::Result<()> {
        dst.clear();

        let iter = self.iter();
        dst.reserve(iter.size_hint().0);

        for result in iter {
            let (tag, value) = result?;
            let value = value.try_into()?;

            if let Some((_, v)) = dst.iter_mut().find(|(t, _)| *t == tag) {
                *v = value;
            } else {
                dst.push((tag, value));
            }
        }

        Ok(())
    }
}

impl<'r> Data<'r> for Box<dyn Data<'r> + 'r> {
    fn is_empty(&self) -> bool {
        (**self).is_empty()
    }

    fn get(&self, tag: &Tag) -> Option<io::Result<Value<'r>>> {
        (**self).get(tag)
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r> {
        (**self).iter()
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<(Tag, ValueBuf)>) -> io::Result<()> {
        (**self).try_clone_into_vec(dst)
    }
}
