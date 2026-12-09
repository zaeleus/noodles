use std::{
    num::NonZero,
    sync::Arc,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};

use super::{multithreaded_reader, multithreaded_writer, writer::CompressionLevelImpl};
use crate::deflate::{Decoder, Encoder};

pub(super) enum Job {
    Inflate {
        id: usize,
        batch: multithreaded_reader::Batch,
        done_tx: multithreaded_reader::DoneTx,
    },
    Deflate {
        id: usize,
        buffer: multithreaded_writer::Buffer,
        compression_level: CompressionLevelImpl,
        done_tx: multithreaded_writer::DoneTx,
    },
}

/// A thread pool for multithreaded BGZF readers and writers.
#[derive(Clone)]
pub struct ThreadPool(Arc<Inner>);

impl ThreadPool {
    /// Creates a thread pool with the given number of workers.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZero;
    /// use noodles_bgzf::io::ThreadPool;
    /// let pool = ThreadPool::new(NonZero::<usize>::MIN);
    /// ```
    pub fn new(worker_count: NonZero<usize>) -> Self {
        let (tx, rx) = crossbeam_channel::unbounded();
        let handles = spawn_workers(worker_count, rx);

        Self(Arc::new(Inner {
            tx: Some(tx),
            handles,
            worker_count,
        }))
    }

    /// Returns the number of workers in the pool.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZero;
    /// use noodles_bgzf::io::ThreadPool;
    /// let pool = ThreadPool::new(NonZero::<usize>::MIN);
    /// assert_eq!(pool.worker_count(), NonZero::<usize>::MIN);
    /// ```
    pub fn worker_count(&self) -> NonZero<usize> {
        self.0.worker_count
    }

    pub(super) fn submit(&self, job: Job) {
        self.0.tx.as_ref().unwrap().send(job).unwrap()
    }
}

struct Inner {
    tx: Option<Sender<Job>>,
    handles: Vec<JoinHandle<()>>,
    worker_count: NonZero<usize>,
}

impl Drop for Inner {
    fn drop(&mut self) {
        self.tx.take();

        for handle in self.handles.drain(..) {
            handle.join().unwrap();
        }
    }
}

fn spawn_workers(worker_count: NonZero<usize>, rx: Receiver<Job>) -> Vec<JoinHandle<()>> {
    (0..worker_count.get())
        .map(|_| {
            let rx = rx.clone();

            thread::spawn(move || {
                let mut decoder = None;
                let mut encoder = None;

                while let Ok(job) = rx.recv() {
                    match job {
                        Job::Inflate { id, batch, done_tx } => {
                            let decoder = decoder.get_or_insert_with(Decoder::new);
                            let result = multithreaded_reader::inflate(decoder, batch);
                            let _ = done_tx.send((id, result));
                        }
                        Job::Deflate {
                            id,
                            buffer,
                            compression_level,
                            done_tx,
                        } => {
                            // The pool can be shared by writers with different compression levels.
                            if encoder
                                .as_ref()
                                .is_some_and(|(level, _)| *level != compression_level)
                            {
                                encoder = None;
                            }

                            let (_, encoder) = encoder.get_or_insert_with(|| {
                                (compression_level, Encoder::new(compression_level))
                            });

                            let result = multithreaded_writer::deflate(encoder, buffer);
                            let _ = done_tx.send((id, result));
                        }
                    }
                }
            })
        })
        .collect()
}
