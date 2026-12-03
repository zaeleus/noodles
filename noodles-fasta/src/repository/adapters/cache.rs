use std::{
    collections::HashMap,
    io,
    sync::{Mutex, MutexGuard},
};

use crate::repository::{Adapter, Sequence};

type Map = HashMap<Vec<u8>, Sequence>;

/// A caching sequence adapter.
pub struct Cache<A> {
    inner: A,
    cache: Mutex<Map>,
}

impl<A> Cache<A>
where
    A: Adapter,
{
    /// Creates a caching adapter.
    pub fn new(inner: A) -> Self {
        Self {
            inner,
            cache: Mutex::new(HashMap::new()),
        }
    }

    fn lock(&self) -> io::Result<MutexGuard<'_, Map>> {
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

        self.lock()?.insert(name.to_vec(), sequence.clone());

        Ok(Some(sequence))
    }
}
