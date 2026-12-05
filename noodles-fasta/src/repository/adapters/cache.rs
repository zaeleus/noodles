use std::{
    collections::HashMap,
    io,
    num::NonZero,
    sync::{Mutex, MutexGuard},
};

use noodles_core::{Position, region::Interval};

use crate::repository::{Adapter, Sequence, resolve_interval};

const DEFAULT_MAX_SIZE: usize = 256 * 1024 * 1024;
const DEFAULT_CHUNK_SIZE: NonZero<usize> = NonZero::new(1024 * 1024).unwrap();

/// A caching sequence adapter.
pub struct Cache<A> {
    inner: A,
    cache: Mutex<LruCache>,
    chunk_size: NonZero<usize>,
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

    fn get_full_or_chunk(&self, name: &[u8], chunk_index: usize) -> io::Result<Option<Hit>> {
        if let Some(hit) = self.lock()?.get_full_or_chunk(name, chunk_index) {
            return Ok(Some(hit));
        }

        let chunk_size = self.chunk_size.get();

        let start = chunk_index
            .checked_mul(chunk_size)
            .and_then(|n| n.checked_add(1))
            .and_then(Position::new)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid interval"))?;

        let end = Position::new(chunk_index.saturating_add(1).saturating_mul(chunk_size)).unwrap();

        let interval = Interval::from(start..=end);

        let Some(sequence) = self.inner.get_interval(name, interval)? else {
            return Ok(None);
        };

        if !sequence.is_empty() {
            self.lock()?
                .insert(name, Some(chunk_index), sequence.clone());
        }

        Ok(Some(Hit::Chunk(sequence)))
    }
}

impl<A> Adapter for Cache<A>
where
    A: Adapter,
{
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        if let Some(sequence) = self.lock()?.get_full(name) {
            return Ok(Some(sequence));
        }

        let Some(sequence) = self.inner.get(name)? else {
            return Ok(None);
        };

        if !sequence.is_empty() {
            self.lock()?.insert(name, None, sequence.clone());
        }

        Ok(Some(sequence))
    }

    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        if interval.start().is_none() && interval.end().is_none() {
            return self.get(name);
        };

        let range = resolve_interval(interval)?;

        let chunk_size = self.chunk_size.get();
        let chunk_index_start = range.start / chunk_size;
        let chunk_index_end = (range.end - 1) / chunk_size;

        if chunk_index_start == chunk_index_end {
            let chunk = match self.get_full_or_chunk(name, chunk_index_start)? {
                Some(Hit::Full(sequence)) => return Ok(Some(sequence.into_slice_range(range))),
                Some(Hit::Chunk(chunk)) => chunk,
                None => return Ok(None),
            };

            let chunk_start = chunk_index_start * chunk_size;
            let start = range.start - chunk_start;
            let end = range.end - chunk_start;

            return Ok(Some(chunk.into_slice_range(start..end)));
        }

        let mut chunks = Vec::new();

        for i in chunk_index_start..=chunk_index_end {
            let chunk = match self.get_full_or_chunk(name, i)? {
                Some(Hit::Full(sequence)) => return Ok(Some(sequence.into_slice_range(range))),
                Some(Hit::Chunk(chunk)) => chunk,
                None => return Ok(None),
            };

            let chunk_start = i * chunk_size;
            let start = range.start.saturating_sub(chunk_start);
            let end = range.end - chunk_start;

            let len = chunk.len();
            let subsequence = chunk.into_slice_range(start..end);

            if !subsequence.is_empty() {
                chunks.push(subsequence);
            }

            if len < chunk_size {
                break;
            }
        }

        match chunks.len() {
            0 => Ok(Some(Sequence::default())),
            1 => Ok(chunks.pop()),
            _ => {
                let len = chunks.iter().map(|sequence| sequence.len()).sum();
                let mut buf = Vec::with_capacity(len);

                for chunk in chunks {
                    buf.extend(chunk.as_ref());
                }

                Ok(Some(Sequence::from(buf)))
            }
        }
    }
}

struct Entry {
    sequence: Sequence,
    last_used: u64,
}

enum Entries {
    Full(Entry),
    Chunks(HashMap<usize, Entry>),
}

impl Entries {
    fn size(&self) -> usize {
        match self {
            Self::Full(entry) => entry.sequence.len(),
            Self::Chunks(chunks) => chunks.values().map(|entry| entry.sequence.len()).sum(),
        }
    }
}

enum Hit {
    Full(Sequence),
    Chunk(Sequence),
}

struct LruCache {
    entries: HashMap<Vec<u8>, Entries>,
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

    fn get_full(&mut self, name: &[u8]) -> Option<Sequence> {
        let Entries::Full(entry) = self.entries.get_mut(name)? else {
            return None;
        };

        entry.last_used = self.counter;
        self.counter += 1;

        Some(entry.sequence.clone())
    }

    fn get_full_or_chunk(&mut self, name: &[u8], chunk_index: usize) -> Option<Hit> {
        match self.entries.get_mut(name)? {
            Entries::Full(entry) => {
                entry.last_used = self.counter;
                self.counter += 1;
                Some(Hit::Full(entry.sequence.clone()))
            }
            Entries::Chunks(chunks) => {
                let entry = chunks.get_mut(&chunk_index)?;
                entry.last_used = self.counter;
                self.counter += 1;
                Some(Hit::Chunk(entry.sequence.clone()))
            }
        }
    }

    fn insert(&mut self, name: &[u8], chunk_index: Option<usize>, sequence: Sequence) {
        let len = sequence.len();

        if len == 0 || len > self.max_size {
            return;
        }

        match chunk_index {
            Some(i) => {
                if let Some(entries) = self.entries.get_mut(name) {
                    match entries {
                        Entries::Full(_) => return,
                        Entries::Chunks(chunks) => {
                            if let Some(entry) = chunks.remove(&i) {
                                self.size -= entry.sequence.len();
                            }

                            if chunks.is_empty() {
                                self.entries.remove(name);
                            }
                        }
                    }
                }
            }
            None => {
                if let Some(entries) = self.entries.remove(name) {
                    self.size -= entries.size();
                }
            }
        }

        while !self.entries.is_empty() && self.size > self.max_size - len {
            let Some((oldest_name, oldest_chunk_index)) = self.find_oldest() else {
                break;
            };

            match oldest_chunk_index {
                Some(i) => {
                    if let Some(Entries::Chunks(chunks)) = self.entries.get_mut(&oldest_name) {
                        if let Some(entry) = chunks.remove(&i) {
                            self.size -= entry.sequence.len();
                        }

                        if chunks.is_empty() {
                            self.entries.remove(&oldest_name);
                        }
                    }
                }
                None => {
                    if let Some(entries) = self.entries.remove(&oldest_name) {
                        self.size -= entries.size();
                    }
                }
            }
        }

        let last_used = self.counter;
        self.counter += 1;

        self.size += len;

        let entry = Entry {
            sequence,
            last_used,
        };

        match chunk_index {
            Some(i) => {
                if let Some(Entries::Chunks(chunks)) = self.entries.get_mut(name) {
                    chunks.insert(i, entry);
                } else {
                    self.entries
                        .insert(name.to_vec(), Entries::Chunks(HashMap::from([(i, entry)])));
                }
            }
            None => {
                self.entries.insert(name.to_vec(), Entries::Full(entry));
            }
        }
    }

    fn find_oldest(&self) -> Option<(Vec<u8>, Option<usize>)> {
        let mut oldest: Option<(&[u8], Option<usize>, u64)> = None;

        for (name, entries) in &self.entries {
            match entries {
                Entries::Full(entry) => {
                    if oldest
                        .map(|(_, _, last_used)| entry.last_used < last_used)
                        .unwrap_or(true)
                    {
                        oldest = Some((name, None, entry.last_used));
                    }
                }
                Entries::Chunks(chunks) => {
                    for (&chunk_index, entry) in chunks {
                        if oldest
                            .map(|(_, _, last_used)| entry.last_used < last_used)
                            .unwrap_or(true)
                        {
                            oldest = Some((name, Some(chunk_index), entry.last_used));
                        }
                    }
                }
            }
        }

        oldest.map(|(name, chunk_index, _)| (name.to_vec(), chunk_index))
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
            chunk_size: NonZero::new(chunk_size).unwrap(),
        }
    }

    fn lru_len(lru: &LruCache) -> usize {
        lru.entries
            .values()
            .map(|entries| match entries {
                Entries::Full(_) => 1,
                Entries::Chunks(chunks) => chunks.len(),
            })
            .sum()
    }

    fn lru_contains_key(lru: &LruCache, name: &[u8], chunk_index: Option<usize>) -> bool {
        match (lru.entries.get(name), chunk_index) {
            (Some(Entries::Full(_)), None) => true,
            (Some(Entries::Chunks(chunks)), Some(i)) => chunks.contains_key(&i),
            _ => false,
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
        assert_eq!(lru_len(&lru), 2);
        assert!(lru_contains_key(&lru, b"sq0", None));
        assert!(lru_contains_key(&lru, b"sq2", None));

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
    fn test_get_with_sequence_gt_max_size() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT"), ("sq1", b"ACGTCGTAGTAC")], 8, 4);

        assert_eq!(cache.get(b"sq0")?, Some(Sequence::from(&b"ACGT"[..])));
        assert_eq!(
            cache.get(b"sq1")?,
            Some(Sequence::from(&b"ACGTCGTAGTAC"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", None));
        assert_eq!(lru.size, 4);

        Ok(())
    }

    #[test]
    fn test_get_replaces_cached_chunks() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGTACGT")], 16, 4);

        let start = const { Position::new(2).unwrap() };
        let end = const { Position::new(3).unwrap() };
        cache.get_interval(b"sq0", (start..=end).into())?;

        assert_eq!(cache.get(b"sq0")?, Some(Sequence::from(&b"ACGTACGT"[..])));

        let lru = cache.lock()?;
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", None));
        assert_eq!(lru.size, 8);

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
        assert_eq!(lru_len(&lru), 2);
        assert!(lru_contains_key(&lru, b"sq0", Some(0)));
        assert!(lru_contains_key(&lru, b"sq0", Some(2)));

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
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", None));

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
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", Some(0)));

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
        assert_eq!(lru_len(&lru), 2);
        assert!(lru_contains_key(&lru, b"sq0", Some(0)));
        assert!(lru_contains_key(&lru, b"sq0", Some(1)));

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

        let lru = cache.lock()?;
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", Some(0)));

        Ok(())
    }

    #[test]
    fn test_get_interval_with_unbounded_interval() -> io::Result<()> {
        let cache = build_cache(&[("sq0", b"ACGT")], 16, 4);

        assert_eq!(
            cache.get_interval(b"sq0", (..).into())?,
            Some(Sequence::from(&b"ACGT"[..]))
        );

        let lru = cache.lock()?;
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", None));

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
        assert_eq!(lru_len(&lru), 1);
        assert!(lru_contains_key(&lru, b"sq0", Some(0)));

        Ok(())
    }
}
