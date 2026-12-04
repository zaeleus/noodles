use std::{
    collections::HashMap,
    io,
    sync::{Mutex, MutexGuard},
};

use noodles_core::{Position, region::Interval};

use crate::repository::{Adapter, Sequence};

const DEFAULT_MAX_SIZE: usize = 256 * 1024 * 1024;
const DEFAULT_CHUNK_SIZE: usize = 1024 * 1024;

type Key = (Vec<u8>, Option<usize>);

/// A caching sequence adapter.
pub struct Cache<A> {
    inner: A,
    cache: Mutex<LruCache>,
    chunk_size: usize,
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
            chunk_size: DEFAULT_CHUNK_SIZE,
        }
    }

    fn lock(&self) -> io::Result<MutexGuard<'_, LruCache>> {
        self.cache
            .lock()
            .map_err(|e| io::Error::other(e.to_string()))
    }

    fn get_chunk(&self, name: &[u8], chunk_index: usize) -> io::Result<Option<Sequence>> {
        let key = (name.to_vec(), Some(chunk_index));

        if let Some(sequence) = self.lock()?.get(&key) {
            return Ok(Some(sequence));
        }

        let start = Position::try_from(chunk_index * self.chunk_size + 1)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

        let end = Position::try_from((chunk_index + 1) * self.chunk_size)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

        let interval = Interval::from(start..=end);

        let Some(sequence) = self.inner.get_interval(name, interval)? else {
            return Ok(None);
        };

        if !sequence.is_empty() {
            self.lock()?.insert(key, sequence.clone());
        }

        Ok(Some(sequence))
    }
}

impl<A> Adapter for Cache<A>
where
    A: Adapter,
{
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        let key = (name.to_vec(), None);

        if let Some(sequence) = self.lock()?.get(&key) {
            return Ok(Some(sequence));
        }

        let Some(sequence) = self.inner.get(name)? else {
            return Ok(None);
        };

        self.lock()?.insert(key, sequence.clone());

        Ok(Some(sequence))
    }

    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        if let (Some(start), Some(end)) = (interval.start(), interval.end())
            && start > end
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid interval",
            ));
        }

        let key = (name.to_vec(), None);

        if let Some(sequence) = self.lock()?.get(&key) {
            return Ok(sequence.slice(interval));
        }

        let Some(end) = interval.end() else {
            return Ok(self.get(name)?.and_then(|s| s.slice(interval)));
        };

        // 0-based [start, end)
        let start = interval.start().map(|p| usize::from(p) - 1).unwrap_or(0);
        let end = usize::from(end);

        let chunk_index_start = start / self.chunk_size;
        let chunk_index_end = (end - 1) / self.chunk_size;

        let mut chunks = Vec::new();

        for i in chunk_index_start..=chunk_index_end {
            let Some(chunk) = self.get_chunk(name, i)? else {
                return Ok(None);
            };

            let chunk_start = i * self.chunk_size;
            let range_start = start.saturating_sub(chunk_start);
            let range_end = (end - chunk_start).min(chunk.len());

            if let Some(subsequence) = chunk.slice_range(range_start..range_end)
                && !subsequence.is_empty()
            {
                chunks.push(subsequence);
            }

            if chunk.len() < self.chunk_size {
                break;
            }
        }

        if chunks.len() == 1 {
            return Ok(chunks.pop());
        }

        let buf: Vec<u8> = chunks.iter().flat_map(|c| c.as_ref()).copied().collect();
        Ok(Some(Sequence::from(buf)))
    }
}

struct Entry {
    sequence: Sequence,
    last_used: u64,
}

struct LruCache {
    entries: HashMap<Key, Entry>,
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

    fn get(&mut self, key: &Key) -> Option<Sequence> {
        let Entry {
            sequence,
            last_used,
        } = self.entries.get_mut(key)?;

        *last_used = self.counter;
        self.counter += 1;

        Some(sequence.clone())
    }

    fn insert(&mut self, key: Key, sequence: Sequence) {
        if self.max_size == 0 {
            return;
        }

        if let Some(entry) = self.entries.remove(&key) {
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
            key,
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
    use crate::{Record, record::Definition, repository::adapters::Records};

    fn build_cache(
        entries: &[(&str, &[u8])],
        max_size: usize,
        chunk_size: usize,
    ) -> Cache<Records> {
        let records: Records = entries
            .iter()
            .map(|(name, sequence)| {
                Record::new(
                    Definition::new(*name, None),
                    crate::record::Sequence::from(sequence.to_vec()),
                )
            })
            .collect();

        Cache {
            inner: records,
            cache: Mutex::new(LruCache::new(max_size)),
            chunk_size,
        }
    }

    #[test]
    fn test_get() -> io::Result<()> {
        let cache = build_cache(
            &[("sq0", b"ACGT"), ("sq1", b"CGTA"), ("sq2", b"GTAC")],
            8,
            4,
        );

        assert_eq!(cache.get(b"sq0")?, Some(Sequence::from(&b"ACGT"[..])));

        cache.get(b"sq1")?;
        cache.get(b"sq0")?;
        cache.get(b"sq2")?;

        assert!(cache.get(b"sq3")?.is_none());

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 2);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), None)));
        assert!(lru.entries.contains_key(&(b"sq2".to_vec(), None)));

        Ok(())
    }

    #[test]
    fn test_get_with_zero_max_size() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT")], 0, 4);
        assert_eq!(cache.get(b"sq0")?, Some(Sequence::from(&b"ACGT"[..])));
        assert!(cache.lock()?.entries.is_empty());
        Ok(())
    }

    #[test]
    fn test_get_interval() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGTCGTAGTAC")], 8, 4);

        let s0 = const { Position::new(1).unwrap() };
        let e0 = const { Position::new(4).unwrap() };
        assert_eq!(
            cache.get_interval(b"sq0", (s0..=e0).into())?,
            Some(Sequence::from(&b"ACGT"[..]))
        );

        let s1 = const { Position::new(5).unwrap() };
        let e1 = const { Position::new(8).unwrap() };
        cache.get_interval(b"sq0", (s1..=e1).into())?;

        cache.get_interval(b"sq0", (s0..=e0).into())?;

        let s1 = const { Position::new(9).unwrap() };
        let e1 = const { Position::new(12).unwrap() };
        cache.get_interval(b"sq0", (s1..=e1).into())?;

        assert!(cache.get_interval(b"sq1", (..).into())?.is_none());

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 2);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), Some(0))));
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), Some(2))));

        Ok(())
    }

    #[test]
    fn test_get_interval_from_full_sequence() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT")], 16, 4);
        cache.get(b"sq0")?;

        let start = Position::MIN;
        let end = const { Position::new(2).unwrap() };
        assert_eq!(
            cache.get_interval(b"sq0", (start..=end).into())?,
            Some(Sequence::from(&b"AC"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 1);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), None)));

        Ok(())
    }

    #[test]
    fn test_get_interval_from_one_chunk() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGTACGT")], 16, 4);

        let start = Position::MIN;
        let end = const { Position::new(2).unwrap() };
        assert_eq!(
            cache.get_interval(b"sq0", (start..=end).into())?,
            Some(Sequence::from(&b"AC"[..]))
        );

        let start = const { Position::new(3).unwrap() };
        let end = const { Position::new(4).unwrap() };
        assert_eq!(
            cache.get_interval(b"sq0", (start..=end).into())?,
            Some(Sequence::from(&b"GT"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 1);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), Some(0))));

        Ok(())
    }

    #[test]
    fn test_get_interval_from_many_chunks() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGTACGT")], 16, 4);

        let start = const { Position::new(3).unwrap() };
        let end = const { Position::new(6).unwrap() };
        assert_eq!(
            cache.get_interval(b"sq0", (start..=end).into())?,
            Some(Sequence::from(&b"GTAC"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 2);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), Some(0))));
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), Some(1))));

        Ok(())
    }

    #[test]
    fn test_get_interval_with_unbounded_end() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT")], 16, 4);

        let start = const { Position::new(3).unwrap() };
        assert_eq!(
            cache.get_interval(b"sq0", (start..).into())?,
            Some(Sequence::from(&b"GT"[..]))
        );

        assert_eq!(
            cache.get_interval(b"sq0", (..).into())?,
            Some(Sequence::from(&b"ACGT"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 1);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), None)));

        Ok(())
    }

    #[test]
    fn test_get_interval_with_invalid_interval() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT")], 16, 4);

        let start = const { Position::new(2).unwrap() };
        let end = Position::MIN;
        assert!(matches!(
            cache.get_interval(b"sq0", (start..=end).into()),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        assert!(cache.lock()?.entries.is_empty());

        Ok(())
    }

    #[test]
    fn test_get_interval_with_end_gt_length() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT")], 16, 4);

        let start = Position::MIN;
        let end = const { Position::new(13).unwrap() };

        assert_eq!(
            cache.get_interval(b"sq0", (start..=end).into())?,
            Some(Sequence::from(&b"ACGT"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru.entries.len(), 1);
        assert!(lru.entries.contains_key(&(b"sq0".to_vec(), Some(0))));

        Ok(())
    }
}
