use std::io;

use crate::{
    Record,
    repository::{Adapter, Sequence},
};

impl Adapter for Vec<Record> {
    fn get(&mut self, name: &[u8]) -> io::Result<Option<Sequence>> {
        Ok(self
            .iter()
            .find(|record| record.name() == name)
            .map(|record| Sequence::from(record.sequence().as_ref())))
    }
}
