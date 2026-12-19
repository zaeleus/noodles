pub mod field;
mod iter;

use std::io;

use bstr::BStr;
use noodles_sam::{self as sam, alignment::record::data::field::Tag};

use self::{field::Value, iter::Iter};

/// CRAM record data.
pub struct Data<'r, 'c: 'r> {
    header: Option<&'c sam::Header>,
    fields: &'r [(Tag, Value<'c>)],
    read_group_id: Option<usize>,
}

impl<'r, 'c: 'r> Data<'r, 'c> {
    pub(super) fn new(
        header: &'c sam::Header,
        fields: &'r [(Tag, Value<'c>)],
        read_group_id: Option<usize>,
    ) -> Self {
        Self {
            header: Some(header),
            fields,
            read_group_id,
        }
    }

    pub(super) fn empty() -> Self {
        Self {
            header: None,
            fields: &[],
            read_group_id: None,
        }
    }

    fn try_clone_into_vec(
        &self,
        dst: &mut Vec<(Tag, sam::alignment::record_buf::data::field::Value)>,
    ) -> io::Result<()> {
        dst.clear();

        let field_count = self.fields.len() + usize::from(self.read_group_id.is_some());
        dst.reserve(field_count);

        for (tag, value) in self.fields {
            dst.push((*tag, value.into()));
        }

        if let Some(header) = self.header
            && let Some(id) = self.read_group_id
        {
            let name = get_read_group_name(header, id)?;
            let value = sam::alignment::record_buf::data::field::Value::String(name.into());

            if let Some((_, v)) = dst.iter_mut().find(|(t, _)| *t == Tag::READ_GROUP) {
                *v = value;
            } else {
                dst.push((Tag::READ_GROUP, value));
            }
        }

        Ok(())
    }
}

impl<'r, 'c: 'r> sam::alignment::record::Data<'r> for Data<'r, 'c> {
    fn is_empty(&self) -> bool {
        self.fields.is_empty()
    }

    fn get(&self, tag: &Tag) -> Option<io::Result<sam::alignment::record::data::field::Value<'r>>> {
        if *tag == Tag::READ_GROUP {
            let header = self.header?;

            return self.read_group_id.map(|id| {
                get_read_group_name(header, id)
                    .map(sam::alignment::record::data::field::Value::String)
            });
        }

        for result in self.iter() {
            match result {
                Ok((t, value)) => {
                    if t == *tag {
                        return Some(Ok(value));
                    }
                }
                Err(e) => return Some(Err(e)),
            }
        }

        None
    }

    fn iter(
        &self,
    ) -> Box<
        dyn Iterator<Item = io::Result<(Tag, sam::alignment::record::data::field::Value<'r>)>> + 'r,
    > {
        Box::new(Iter::new(self.header, self.fields, self.read_group_id))
    }

    fn try_clone_into_vec(
        &self,
        dst: &mut Vec<(Tag, sam::alignment::record_buf::data::field::Value)>,
    ) -> io::Result<()> {
        self.try_clone_into_vec(dst)
    }
}

fn get_read_group_name(header: &sam::Header, read_group_id: usize) -> io::Result<&BStr> {
    header
        .read_groups()
        .get_index(read_group_id)
        .map(|(name, _)| name.as_ref())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid read group ID"))
}
