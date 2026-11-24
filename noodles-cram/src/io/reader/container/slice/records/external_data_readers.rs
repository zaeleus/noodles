use crate::container::block;

pub struct ExternalDataReaders<'c> {
    ids: Vec<block::ContentId>,
    readers: Vec<&'c [u8]>,
}

impl<'c> ExternalDataReaders<'c> {
    pub fn new() -> Self {
        Self {
            ids: Vec::new(),
            readers: Vec::new(),
        }
    }

    pub fn insert(&mut self, id: block::ContentId, reader: &'c [u8]) {
        if let Some(i) = self.get_index_of(&id) {
            self.readers[i] = reader;
        } else {
            self.ids.push(id);
            self.readers.push(reader);
        }
    }

    pub fn get_index_of(&self, id: &block::ContentId) -> Option<usize> {
        self.ids.iter().position(|k| k == id)
    }

    pub fn get_index_mut(&mut self, i: usize) -> &mut &'c [u8] {
        &mut self.readers[i]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_insert() {
        let mut readers = ExternalDataReaders::new();

        readers.insert(0, b"z");
        readers.insert(0, b"a");
        readers.insert(63, b"b");
        readers.insert(64, b"y");
        readers.insert(64, b"c");

        assert_eq!(readers.ids, [0, 63, 64]);
        assert_eq!(readers.readers, [&b"a"[..], &b"b"[..], &b"c"[..]]);
    }

    #[test]
    fn test_get_index_of() {
        let mut readers = ExternalDataReaders::new();

        readers.insert(0, b"a");
        readers.insert(63, b"b");
        readers.insert(64, b"c");

        assert_eq!(readers.get_index_of(&0), Some(0));
        assert!(readers.get_index_of(&1).is_none());
        assert_eq!(readers.get_index_of(&63), Some(1));
        assert_eq!(readers.get_index_of(&64), Some(2));
        assert!(readers.get_index_of(&65).is_none());
    }

    #[test]
    fn test_get_index_mut() {
        let mut readers = ExternalDataReaders::new();

        readers.insert(0, b"a");
        readers.insert(63, b"b");
        readers.insert(64, b"c");

        assert_eq!(readers.get_index_mut(0), &mut &b"a"[..]);
        assert_eq!(readers.get_index_mut(1), &mut &b"b"[..]);
        assert_eq!(readers.get_index_mut(2), &mut &b"c"[..]);
    }
}
