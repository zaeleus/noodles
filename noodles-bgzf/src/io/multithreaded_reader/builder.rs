use std::{io::Read, num::NonZero};

use super::{Batch, Block, MultithreadedReader, State};
use crate::io::ThreadPool;

enum Pool {
    WorkerCount(NonZero<usize>),
    ThreadPool(ThreadPool),
}

/// A multithreaded BGZF reader builder.
pub struct Builder {
    pool: Pool,
}

impl Builder {
    /// Sets the worker count.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZero;
    /// use noodles_bgzf as bgzf;;
    ///
    /// let builder = bgzf::io::multithreaded_reader::Builder::default()
    ///     .set_worker_count(NonZero::<usize>::MIN);
    /// ```
    pub fn set_worker_count(mut self, worker_count: NonZero<usize>) -> Self {
        self.pool = Pool::WorkerCount(worker_count);
        self
    }

    /// Sets a thread pool.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZero;
    /// use noodles_bgzf::{self as bgzf, io::ThreadPool};
    ///
    /// let pool = ThreadPool::new(NonZero::<usize>::MIN);
    /// let builder = bgzf::io::multithreaded_reader::Builder::default()
    ///     .set_thread_pool(pool);
    /// ```
    pub fn set_thread_pool(mut self, pool: ThreadPool) -> Self {
        self.pool = Pool::ThreadPool(pool);
        self
    }

    /// Builds a multithreaded BGZF reader from a reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    ///
    /// let builder = bgzf::io::multithreaded_reader::Builder::default()
    ///     .build_from_reader(io::empty());
    /// ```
    pub fn build_from_reader<R>(self, reader: R) -> MultithreadedReader<R>
    where
        R: Read + Send + 'static,
    {
        let pool = match self.pool {
            Pool::WorkerCount(worker_count) => ThreadPool::new(worker_count),
            Pool::ThreadPool(pool) => pool,
        };

        MultithreadedReader {
            pool,
            state: State::Paused(reader),
            position: 0,
            remainder_buf: Vec::new(),
            batches: Vec::new(),
            batch: Batch::default(),
            block: Block::default(),
        }
    }
}

impl Default for Builder {
    fn default() -> Self {
        Self {
            pool: Pool::WorkerCount(NonZero::<usize>::MIN),
        }
    }
}
