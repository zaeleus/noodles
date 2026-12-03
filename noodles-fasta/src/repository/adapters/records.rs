use std::{collections::HashMap, io};

use crate::{
    Record,
    repository::{Adapter, Sequence},
};

/// An in-memory records adapter.
#[derive(Default)]
pub struct Records(HashMap<Vec<u8>, Sequence>);

impl Adapter for Records {
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        Ok(self.0.get(name).cloned())
    }
}

impl From<Vec<Record>> for Records {
    fn from(records: Vec<Record>) -> Self {
        records.into_iter().collect()
    }
}

impl FromIterator<Record> for Records {
    fn from_iter<I: IntoIterator<Item = Record>>(iter: I) -> Self {
        let map = iter
            .into_iter()
            .map(|record| {
                let name = record.name().to_vec();
                let sequence = Sequence::from(record.into_sequence().into_inner());
                (name, sequence)
            })
            .collect();

        Self(map)
    }
}
