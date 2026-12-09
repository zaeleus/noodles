use std::{io::Write, num::NonZero};

use super::{Buffer, MultithreadedWriter, PositionResolver, State};
use crate::io::{ThreadPool, writer::CompressionLevel};

enum Pool {
    WorkerCount(NonZero<usize>),
    ThreadPool(ThreadPool),
}

/// A multithreaded BGZF writer builder.
pub struct Builder {
    pool: Pool,
    compression_level: CompressionLevel,
    track_positions: bool,
}

impl Builder {
    /// Sets the compression level.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bgzf::{self as bgzf, io::writer::CompressionLevel};
    ///
    /// let builder = bgzf::io::multithreaded_writer::Builder::default()
    ///     .set_compression_level(CompressionLevel::default());
    /// ```
    pub fn set_compression_level(mut self, compression_level: CompressionLevel) -> Self {
        self.compression_level = compression_level;
        self
    }

    /// Sets the worker count.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZero;
    /// use noodles_bgzf as bgzf;;
    ///
    /// let builder = bgzf::io::multithreaded_writer::Builder::default()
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
    /// let builder = bgzf::io::multithreaded_writer::Builder::default()
    ///     .set_thread_pool(pool);
    /// ```
    pub fn set_thread_pool(mut self, pool: ThreadPool) -> Self {
        self.pool = Pool::ThreadPool(pool);
        self
    }

    /// Sets whether compressed block positions are tracked for virtual position resolution.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bgzf as bgzf;
    /// let builder = bgzf::io::multithreaded_writer::Builder::default().track_positions(true);
    /// ```
    pub fn track_positions(mut self, value: bool) -> Self {
        self.track_positions = value;
        self
    }

    /// Builds a multithreaded BGZF writer from a writer.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bgzf as bgzf;
    ///
    /// let builder = bgzf::io::multithreaded_writer::Builder::default()
    ///     .build_from_writer(io::sink());
    /// ```
    pub fn build_from_writer<W>(self, writer: W) -> MultithreadedWriter<W>
    where
        W: Write + Send + 'static,
    {
        let pool = match self.pool {
            Pool::WorkerCount(worker_count) => ThreadPool::new(worker_count),
            Pool::ThreadPool(pool) => pool,
        };

        let (block_size_tx, position_resolver) = if self.track_positions {
            let (tx, rx) = crossbeam_channel::unbounded();
            (Some(tx), Some(PositionResolver::new(rx)))
        } else {
            (None, None)
        };

        MultithreadedWriter {
            pool,
            state: State::Paused(writer),
            buffer: Buffer::default(),
            next_id: 0,
            block_size_tx,
            position_resolver,
            compression_level: self.compression_level.into(),
        }
    }
}

impl Default for Builder {
    fn default() -> Self {
        Self {
            pool: Pool::WorkerCount(NonZero::<usize>::MIN),
            compression_level: CompressionLevel::default(),
            track_positions: false,
        }
    }
}
