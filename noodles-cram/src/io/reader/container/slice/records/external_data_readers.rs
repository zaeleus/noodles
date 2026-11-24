use crate::container::block;

const LOW_READER_COUNT: usize = 64;
const LOW_READER_COUNT_I32: i32 = LOW_READER_COUNT as i32;

pub struct ExternalDataReaders<'c> {
    readers: Vec<&'c [u8]>,
    low_indices: [Option<usize>; LOW_READER_COUNT],
    high_indices: Vec<(block::ContentId, usize)>,
}

impl<'c> ExternalDataReaders<'c> {
    pub fn new() -> Self {
        Self {
            readers: Vec::new(),
            low_indices: [None; LOW_READER_COUNT],
            high_indices: Vec::new(),
        }
    }

    pub fn insert(&mut self, id: block::ContentId, reader: &'c [u8]) {
        if let Some(i) = self.get_index_of(&id) {
            self.readers[i] = reader;
            return;
        }

        let i = self.readers.len();
        self.readers.push(reader);

        match id {
            j @ 0..LOW_READER_COUNT_I32 => {
                self.low_indices[j as usize] = Some(i);
            }
            _ => {
                self.high_indices.push((id, i));
            }
        }
    }

    pub fn get_mut(&mut self, id: &block::ContentId) -> Option<&mut &'c [u8]> {
        self.get_index_of(id).map(|i| &mut self.readers[i])
    }

    pub fn get_index_of(&self, id: &block::ContentId) -> Option<usize> {
        match *id {
            i @ 0..LOW_READER_COUNT_I32 => self.low_indices[i as usize],
            _ => self
                .high_indices
                .iter()
                .find(|(k, _)| k == id)
                .map(|(_, i)| *i),
        }
    }

    pub fn get_index_mut(&mut self, i: usize) -> &mut &'c [u8] {
        &mut self.readers[i]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_new() {
        let readers = ExternalDataReaders::new();
        assert!(readers.readers.is_empty());
        assert!(readers.low_indices.iter().all(|i| i.is_none()));
        assert!(readers.high_indices.is_empty());
    }

    #[test]
    fn test_insert() {
        let mut readers = ExternalDataReaders::new();

        readers.insert(0, b"z");
        readers.insert(0, b"a");
        readers.insert(LOW_READER_COUNT_I32 - 1, b"b");
        readers.insert(LOW_READER_COUNT_I32, b"y");
        readers.insert(LOW_READER_COUNT_I32, b"c");

        assert_eq!(readers.readers, [&b"a"[..], &b"b"[..], &b"c"[..]]);
        assert_eq!(readers.low_indices[0], Some(0));
        assert_eq!(readers.low_indices[63], Some(1));
        assert_eq!(readers.high_indices, [(64, 2)]);
    }

    #[test]
    fn test_get_mut() {
        let mut readers = ExternalDataReaders::new();

        readers.insert(0, b"a");
        readers.insert(LOW_READER_COUNT_I32 - 1, b"b");
        readers.insert(LOW_READER_COUNT_I32, b"c");

        assert_eq!(readers.get_mut(&0), Some(&mut &b"a"[..]));
        assert!(readers.get_mut(&1).is_none());
        assert_eq!(readers.get_mut(&63), Some(&mut &b"b"[..]));
        assert_eq!(readers.get_mut(&64), Some(&mut &b"c"[..]));
        assert!(readers.get_mut(&65).is_none());
    }

    #[test]
    fn test_get_index_of() {
        let mut readers = ExternalDataReaders::new();

        readers.insert(0, b"a");
        readers.insert(LOW_READER_COUNT_I32 - 1, b"b");
        readers.insert(LOW_READER_COUNT_I32, b"c");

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
        readers.insert(LOW_READER_COUNT_I32 - 1, b"b");
        readers.insert(LOW_READER_COUNT_I32, b"c");

        assert_eq!(readers.get_index_mut(0), &mut &b"a"[..]);
        assert_eq!(readers.get_index_mut(1), &mut &b"b"[..]);
        assert_eq!(readers.get_index_mut(2), &mut &b"c"[..]);
    }
}
