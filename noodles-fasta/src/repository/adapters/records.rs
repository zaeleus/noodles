use std::io;

use crate::{
    Record,
    repository::{Adapter, Sequence},
};

impl Adapter for Vec<Record> {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<Sequence>> {
        self.iter()
            .find(|record| record.name() == name)
            .map(|record| Ok(Sequence::from(record.sequence().as_ref())))
    }
}
