/// A logical position in a multithreaded BGZF writer stream.
///
/// A logical position is a deferred [`crate::VirtualPosition`]. It is created with
/// [`super::MultithreadedWriter::logical_position`].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct LogicalPosition {
    block_id: usize,
    uncompressed_position: u16,
}

impl LogicalPosition {
    pub(super) fn new(block_id: usize, uncompressed_position: u16) -> Self {
        Self {
            block_id,
            uncompressed_position,
        }
    }
}
