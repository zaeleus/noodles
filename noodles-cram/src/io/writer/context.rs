use std::io;

use noodles_fasta as fasta;
use noodles_sam as sam;

use crate::{container::BlockContentEncoderMap, file_definition::Version};

const DEFAULT_RECORDS_PER_SLICE: usize = 10240;

#[derive(Clone, Debug)]
pub struct Context {
    pub reference_sequence_repository: fasta::Repository,
    last_reference_sequence: Option<(usize, fasta::repository::Sequence)>,
    pub records_per_slice: usize,
    pub preserve_read_names: bool,
    pub encode_alignment_start_positions_as_deltas: bool,
    pub version: Version,
    pub block_content_encoder_map: BlockContentEncoderMap,
}

impl Context {
    pub fn get_reference_sequence(
        &mut self,
        header: &sam::Header,
        id: usize,
    ) -> io::Result<&fasta::repository::Sequence> {
        if self
            .last_reference_sequence
            .as_ref()
            .is_some_and(|(i, _)| *i == id)
        {
            let (_, reference_sequence) = self.last_reference_sequence.as_ref().unwrap();
            Ok(reference_sequence)
        } else {
            let (name, _) = header.reference_sequences().get_index(id).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing reference sequence ID")
            })?;

            let sequence = self
                .reference_sequence_repository
                .get(name)?
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::NotFound, "missing reference sequence")
                })?;

            let (_, reference_sequence) = self.last_reference_sequence.insert((id, sequence));

            Ok(reference_sequence)
        }
    }
}

impl Default for Context {
    fn default() -> Self {
        Self {
            reference_sequence_repository: fasta::Repository::default(),
            last_reference_sequence: None,
            records_per_slice: DEFAULT_RECORDS_PER_SLICE,
            preserve_read_names: true,
            encode_alignment_start_positions_as_deltas: true,
            version: Version::default(),
            block_content_encoder_map: BlockContentEncoderMap::default(),
        }
    }
}
