use std::collections::VecDeque;

use crossbeam_channel::Receiver;

use super::LogicalPosition;
use crate::VirtualPosition;

pub(super) struct PositionResolver {
    rx: Receiver<usize>,
    first_block_id: usize,
    positions: VecDeque<u64>,
}

impl PositionResolver {
    pub(super) fn new(rx: Receiver<usize>) -> Self {
        Self {
            rx,
            first_block_id: 0,
            positions: VecDeque::from([0]),
        }
    }

    pub(super) fn resolve(&mut self, position: LogicalPosition) -> Option<VirtualPosition> {
        self.drain();

        let i = position.block_id().checked_sub(self.first_block_id)?;
        let compressed_position = *self.positions.get(i)?;

        self.positions.drain(..i);
        self.first_block_id = position.block_id();

        let uncompressed_position = position.uncompressed_position();
        Some(VirtualPosition::try_from((compressed_position, uncompressed_position)).unwrap())
    }

    fn drain(&mut self) {
        let mut last_position = *self.positions.back().unwrap();

        for block_size in self.rx.try_iter() {
            last_position += block_size as u64;
            self.positions.push_back(last_position);
        }
    }
}
