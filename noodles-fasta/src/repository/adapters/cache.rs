use std::{
    collections::HashMap,
    io,
    sync::{Mutex, MutexGuard},
};

use crate::repository::{Adapter, Sequence};

const DEFAULT_MAX_SIZE: usize = 256 * 1024 * 1024;

/// A caching sequence adapter.
pub struct Cache<A> {
    inner: A,
    cache: Mutex<LruCache>,
}

impl<A> Cache<A>
where
    A: Adapter,
{
    /// Creates a caching adapter.
    pub fn new(inner: A) -> Self {
        Self {
            inner,
            cache: Mutex::new(LruCache::new(DEFAULT_MAX_SIZE)),
        }
    }

    fn lock(&self) -> io::Result<MutexGuard<'_, LruCache>> {
        self.cache
            .lock()
            .map_err(|e| io::Error::other(e.to_string()))
    }
}

impl<A> Adapter for Cache<A>
where
    A: Adapter,
{
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        if let Some(sequence) = self.lock()?.get(name) {
            return Ok(Some(sequence.clone()));
        }

        let Some(sequence) = self.inner.get(name)? else {
            return Ok(None);
        };

        self.lock()?.insert(name, sequence.clone());

        Ok(Some(sequence))
    }
}

struct Entry {
    sequence: Sequence,
    last_used: u64,
}

struct LruCache {
    entries: HashMap<Vec<u8>, Entry>,
    counter: u64,
    size: usize,
    max_size: usize,
}

impl LruCache {
    fn new(max_size: usize) -> Self {
        Self {
            entries: HashMap::new(),
            counter: 0,
            size: 0,
            max_size,
        }
    }

    fn get(&mut self, name: &[u8]) -> Option<Sequence> {
        let Entry {
            sequence,
            last_used,
        } = self.entries.get_mut(name)?;

        *last_used = self.counter;
        self.counter += 1;

        Some(sequence.clone())
    }

    fn insert(&mut self, name: &[u8], sequence: Sequence) {
        if self.max_size == 0 {
            return;
        }

        if let Some(entry) = self.entries.remove(name) {
            self.size -= entry.sequence.as_ref().len();
        }

        let len = sequence.as_ref().len();

        while !self.entries.is_empty() && self.size.saturating_add(len) > self.max_size {
            let Some(oldest_key) = self
                .entries
                .iter()
                .min_by_key(|(_, entry)| entry.last_used)
                .map(|(k, _)| k.clone())
            else {
                break;
            };

            if let Some(entry) = self.entries.remove(&oldest_key) {
                self.size -= entry.sequence.as_ref().len();
            }
        }

        let last_used = self.counter;
        self.counter += 1;

        self.size += len;

        self.entries.insert(
            name.to_vec(),
            Entry {
                sequence,
                last_used,
            },
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_insert() {
        let sq0 = Sequence::from(&b"ACGT"[..]);
        let sq1 = Sequence::from(&b"CGTA"[..]);
        let sq2 = Sequence::from(&b"GTAC"[..]);

        let mut cache = LruCache::new(8);

        cache.insert(b"sq0", sq0.clone());
        cache.insert(b"sq1", sq1);

        cache.get(b"sq0");

        cache.insert(b"sq2", sq2.clone());

        assert_eq!(cache.get(b"sq0"), Some(sq0));
        assert!(cache.get(b"sq1").is_none());
        assert_eq!(cache.get(b"sq2"), Some(sq2));
    }

    #[test]
    fn test_insert_with_zero_max_size() {
        let mut cache = LruCache::new(0);
        let sequence = Sequence::from(&b"ACGT"[..]);
        cache.insert(b"sq0", sequence);
        assert!(cache.get(b"sq0").is_none());
    }
}
