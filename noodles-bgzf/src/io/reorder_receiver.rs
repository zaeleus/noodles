use std::io;

use crossbeam_channel::Receiver;

pub(super) struct ReorderReceiver<T> {
    rx: Receiver<(usize, io::Result<T>)>,
    results: Vec<Option<io::Result<T>>>,
    next_id: usize,
}

impl<T> ReorderReceiver<T> {
    pub(super) fn new(rx: Receiver<(usize, io::Result<T>)>, capacity: usize) -> Self {
        Self {
            rx,
            results: (0..capacity).map(|_| None).collect(),
            next_id: 0,
        }
    }

    pub(super) fn recv(&mut self) -> io::Result<Option<T>> {
        let id = self.next_id % self.results.len();

        if let Some(result) = self.results[id].take() {
            self.next_id += 1;
            return result.map(Some);
        }

        while let Ok((id, result)) = self.rx.recv() {
            if id == self.next_id {
                self.next_id += 1;
                return result.map(Some);
            }

            let i = id % self.results.len();
            self.results[i] = Some(result);
        }

        Ok(None)
    }

    pub(super) fn drain<F>(mut self, mut f: F) -> Option<io::Error>
    where
        F: FnMut(T) -> Option<io::Error>,
    {
        let mut err = None;

        for result in &mut self.results {
            match result.take() {
                Some(Ok(v)) => {
                    if let Some(e) = f(v) {
                        err.get_or_insert(e);
                    }
                }
                Some(Err(e)) => {
                    err.get_or_insert(e);
                }
                None => {}
            }
        }

        while let Ok((_, result)) = self.rx.recv() {
            match result {
                Ok(v) => {
                    if let Some(e) = f(v) {
                        err.get_or_insert(e);
                    }
                }
                Err(e) => {
                    err.get_or_insert(e);
                }
            }
        }

        err
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_reorder_reciever_recv() -> io::Result<()> {
        let (tx, rx) = crossbeam_channel::bounded(4);
        let mut reorder_rx = ReorderReceiver::new(rx, 3);

        tx.send((2, Ok(2))).unwrap();
        tx.send((0, Ok(0))).unwrap();
        tx.send((1, Ok(1))).unwrap();
        drop(tx);

        assert_eq!(reorder_rx.recv()?, Some(0));
        assert_eq!(reorder_rx.recv()?, Some(1));
        assert_eq!(reorder_rx.recv()?, Some(2));
        assert!(reorder_rx.recv()?.is_none());

        Ok(())
    }
}
