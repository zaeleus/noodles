use std::{
    num::NonZero,
    sync::Arc,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};

use crate::deflate::Decoder;

use super::multithreaded_reader;

pub(super) enum Job {
    Inflate {
        id: usize,
        batch: multithreaded_reader::Batch,
        done_tx: multithreaded_reader::DoneTx,
    },
}

#[derive(Clone)]
pub(super) struct ThreadPool(Arc<Inner>);

impl ThreadPool {
    pub(super) fn new(worker_count: NonZero<usize>) -> Self {
        let (tx, rx) = crossbeam_channel::unbounded();
        let handles = spawn_workers(worker_count, rx);

        Self(Arc::new(Inner {
            tx: Some(tx),
            handles,
            worker_count,
        }))
    }

    pub(super) fn worker_count(&self) -> NonZero<usize> {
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

                while let Ok(job) = rx.recv() {
                    match job {
                        Job::Inflate { id, batch, done_tx } => {
                            let decoder = decoder.get_or_insert_with(Decoder::new);
                            let result = multithreaded_reader::inflate(decoder, batch);
                            let _ = done_tx.send((id, result));
                        }
                    }
                }
            })
        })
        .collect()
}
