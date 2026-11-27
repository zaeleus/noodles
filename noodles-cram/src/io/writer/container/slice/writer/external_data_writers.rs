use std::{iter, vec};

use crate::container::block;

pub struct ExternalDataWriters {
    ids: Vec<block::ContentId>,
    writers: Vec<Vec<u8>>,
}

impl ExternalDataWriters {
    pub fn new() -> Self {
        Self {
            ids: Vec::new(),
            writers: Vec::new(),
        }
    }

    pub fn insert(&mut self, id: block::ContentId, writer: Vec<u8>) {
        if let Some(i) = self.get_index_of(&id) {
            self.writers[i] = writer;
        } else {
            self.ids.push(id);
            self.writers.push(writer);
        }
    }

    pub fn get_mut(&mut self, id: &block::ContentId) -> Option<&mut Vec<u8>> {
        self.get_index_of(id).map(|i| self.get_index_mut(i))
    }

    pub fn get_index_of(&self, id: &block::ContentId) -> Option<usize> {
        self.ids.iter().position(|k| k == id)
    }

    pub fn get_index_mut(&mut self, i: usize) -> &mut Vec<u8> {
        &mut self.writers[i]
    }
}

impl IntoIterator for ExternalDataWriters {
    type Item = (block::ContentId, Vec<u8>);
    type IntoIter = iter::Zip<vec::IntoIter<block::ContentId>, vec::IntoIter<Vec<u8>>>;

    fn into_iter(self) -> Self::IntoIter {
        self.ids.into_iter().zip(self.writers)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_insert() {
        let mut writers = ExternalDataWriters::new();

        writers.insert(0, b"z".to_vec());
        writers.insert(0, b"a".to_vec());
        writers.insert(63, b"b".to_vec());
        writers.insert(64, b"y".to_vec());
        writers.insert(64, b"c".to_vec());

        assert_eq!(writers.ids, [0, 63, 64]);
        assert_eq!(
            writers.writers,
            [b"a".to_vec(), b"b".to_vec(), b"c".to_vec()]
        );
    }

    #[test]
    fn test_get_mut() {
        let mut writers = ExternalDataWriters::new();

        writers.insert(0, b"a".to_vec());
        writers.insert(63, b"b".to_vec());
        writers.insert(64, b"c".to_vec());

        assert_eq!(writers.get_mut(&0), Some(&mut b"a".to_vec()));
        assert!(writers.get_mut(&1).is_none());
        assert_eq!(writers.get_mut(&63), Some(&mut b"b".to_vec()));
        assert_eq!(writers.get_mut(&64), Some(&mut b"c".to_vec()));
        assert!(writers.get_mut(&65).is_none());
    }

    #[test]
    fn test_get_index_of() {
        let mut writers = ExternalDataWriters::new();

        writers.insert(0, b"a".to_vec());
        writers.insert(63, b"b".to_vec());
        writers.insert(64, b"c".to_vec());

        assert_eq!(writers.get_index_of(&0), Some(0));
        assert!(writers.get_index_of(&1).is_none());
        assert_eq!(writers.get_index_of(&63), Some(1));
        assert_eq!(writers.get_index_of(&64), Some(2));
        assert!(writers.get_index_of(&65).is_none());
    }

    #[test]
    fn test_get_index_mut() {
        let mut writers = ExternalDataWriters::new();

        writers.insert(0, b"a".to_vec());
        writers.insert(63, b"b".to_vec());
        writers.insert(64, b"c".to_vec());

        assert_eq!(writers.get_index_mut(0), &mut b"a".to_vec());
        assert_eq!(writers.get_index_mut(1), &mut b"b".to_vec());
        assert_eq!(writers.get_index_mut(2), &mut b"c".to_vec());
    }

    #[test]
    fn test_into_iter() {
        let mut writers = ExternalDataWriters::new();

        writers.insert(0, b"a".to_vec());
        writers.insert(63, b"b".to_vec());
        writers.insert(64, b"c".to_vec());

        let actual: Vec<_> = writers.into_iter().collect();
        let expected = [(0, b"a".to_vec()), (63, b"b".to_vec()), (64, b"c".to_vec())];
        assert_eq!(actual, expected);
    }
}
