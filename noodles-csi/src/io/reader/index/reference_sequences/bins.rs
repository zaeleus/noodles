mod chunks;

use std::{
    error, fmt,
    io::{self, Read},
    num,
};

use indexmap::IndexMap;
use noodles_bgzf as bgzf;

pub use self::chunks::read_chunks;
use super::read_metadata;
use crate::{
    binning_index::index::reference_sequence::{Bin, Metadata, index::BinnedIndex},
    io::reader::num::{read_i32_le, read_u32_le, read_u64_le},
};

/// An error returned when CSI reference sequence bins fail to be read.
#[derive(Debug)]
pub enum ReadError {
    /// An I/O error.
    Io(io::Error),
    /// The bin count is invalid.
    InvalidBinCount(num::TryFromIntError),
    /// The depth is invalid.
    InvalidDepth,
    /// A bin ID is invalid.
    InvalidBinId(num::TryFromIntError),
    /// A bin is duplicated.
    DuplicateBin(usize),
    /// Metadata is invalid.
    InvalidMetadata(super::metadata::ReadError),
    /// Bin chunks are invalid.
    InvalidChunks(chunks::ReadError),
}

impl error::Error for ReadError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::InvalidBinCount(e) => Some(e),
            Self::InvalidBinId(e) => Some(e),
            Self::InvalidDepth => None,
            Self::DuplicateBin(_) => None,
            Self::InvalidMetadata(e) => Some(e),
            Self::InvalidChunks(e) => Some(e),
        }
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(_) => write!(f, "I/O error"),
            Self::InvalidBinCount(_) => write!(f, "invalid bin count"),
            Self::InvalidDepth => write!(f, "invalid depth"),
            Self::InvalidBinId(_) => write!(f, "invalid bin ID"),
            Self::DuplicateBin(id) => write!(f, "duplicate bin: {id}"),
            Self::InvalidMetadata(_) => write!(f, "invalid metadata"),
            Self::InvalidChunks(_) => write!(f, "invalid chunks"),
        }
    }
}

impl From<io::Error> for ReadError {
    fn from(e: io::Error) -> Self {
        Self::Io(e)
    }
}

const MAX_INITIAL_CAPACITY: usize = 1 << 16;

#[allow(clippy::type_complexity)]
pub(super) fn read_bins<R>(
    reader: &mut R,
    depth: u8,
) -> Result<(IndexMap<usize, Bin>, BinnedIndex, Option<Metadata>), ReadError>
where
    R: Read,
{
    let bin_count = read_bin_count(reader)?;

    // `bin_count` is untrusted; the maps grow past this as bins are read.
    let capacity = bin_count.min(MAX_INITIAL_CAPACITY);
    let mut bins = IndexMap::with_capacity(capacity);
    let mut index = BinnedIndex::with_capacity(capacity);

    let metadata_id = Bin::metadata_id(depth).ok_or(ReadError::InvalidDepth)?;
    let mut metadata = None;

    for _ in 0..bin_count {
        let id = read_u32_le(reader)
            .map_err(ReadError::Io)
            .and_then(|n| usize::try_from(n).map_err(ReadError::InvalidBinId))?;

        let loffset = read_u64_le(reader).map(bgzf::VirtualPosition::from)?;

        let is_duplicate = if id == metadata_id {
            let m = read_metadata(reader).map_err(ReadError::InvalidMetadata)?;
            metadata.replace(m).is_some()
        } else {
            index.insert(id, loffset);

            let chunks = read_chunks(reader).map_err(ReadError::InvalidChunks)?;
            let bin = Bin::new(chunks);
            bins.insert(id, bin).is_some()
        };

        if is_duplicate {
            return Err(ReadError::DuplicateBin(id));
        }
    }

    Ok((bins, index, metadata))
}

fn read_bin_count<R>(reader: &mut R) -> Result<usize, ReadError>
where
    R: Read,
{
    let n = read_i32_le(reader)?;
    usize::try_from(n).map_err(ReadError::InvalidBinCount)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_bins() -> Result<(), ReadError> {
        const DEPTH: u8 = 5;

        let data = [
            0x00, 0x00, 0x00, 0x00, // n_bin = 0
        ];
        let mut reader = &data[..];
        let (actual_bins, actual_index, actual_metadata) = read_bins(&mut reader, DEPTH)?;
        assert!(actual_bins.is_empty());
        assert!(actual_index.is_empty());
        assert!(actual_metadata.is_none());

        let data = [
            0x02, 0x00, 0x00, 0x00, // n_bin = 2
            0x00, 0x00, 0x00, 0x00, // bins[0].id = 0
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].loffset = 0
            0x00, 0x00, 0x00, 0x00, // bins[0].n_chunk = 0
            0x4a, 0x92, 0x00, 0x00, // bins[1].id = 37450
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].loffset = 0
            0x02, 0x00, 0x00, 0x00, // bins[1].n_chunk = 2
            0x62, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_beg = 610
            0x3d, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_end = 1597
            0x37, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_mapped = 55
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_unmapped = 0
        ];
        let mut reader = &data[..];
        let (actual_bins, actual_index, actual_metadata) = read_bins(&mut reader, DEPTH)?;
        assert_eq!(actual_bins.len(), 1);
        assert!(actual_bins.get(&0).is_some());
        assert_eq!(
            actual_index,
            [(0, bgzf::VirtualPosition::from(0))]
                .into_iter()
                .collect::<IndexMap<_, _>>()
        );
        assert!(actual_metadata.is_some());

        let data = [
            0x01, 0x00, 0x00, 0x00, // n_bin = 1
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader, DEPTH),
            Err(ReadError::Io(e)) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        let data = [
            0x02, 0x00, 0x00, 0x00, // n_bin = 2
            0x00, 0x00, 0x00, 0x00, // bins[0].id = 0
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].loffset = 0
            0x00, 0x00, 0x00, 0x00, // bins[0].n_chunk = 0
            0x00, 0x00, 0x00, 0x00, // bins[1].id = 0
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].loffset = 0
            0x00, 0x00, 0x00, 0x00, // bins[1].n_chunk = 0
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader, DEPTH),
            Err(ReadError::DuplicateBin(0))
        ));

        let data = [
            0x02, 0x00, 0x00, 0x00, // n_bin = 2
            0x4a, 0x92, 0x00, 0x00, // bins[0].id = 37450
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].loffset = 0
            0x02, 0x00, 0x00, 0x00, // bins[0].n_chunk = 2
            0x62, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.ref_beg = 610
            0x3d, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.ref_end = 1597
            0x37, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.n_mapped = 55
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.n_unmapped = 0
            0x4a, 0x92, 0x00, 0x00, // bins[1].id = 37450
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].loffset = 0
            0x02, 0x00, 0x00, 0x00, // bins[1].n_chunk = 2
            0x62, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_beg = 610
            0x3d, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_end = 1597
            0x37, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_mapped = 55
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_unmapped = 0
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader, DEPTH),
            Err(ReadError::DuplicateBin(37450))
        ));

        Ok(())
    }

    #[test]
    fn test_read_bin_count() -> Result<(), ReadError> {
        assert_eq!(read_bin_count(&mut &[0x00, 0x00, 0x00, 0x00][..])?, 0);
        assert_eq!(read_bin_count(&mut &[0x08, 0x00, 0x00, 0x00][..])?, 8);

        #[cfg(not(target_pointer_width = "16"))]
        assert_eq!(
            read_bin_count(&mut &[0xff, 0xff, 0xff, 0x7f][..])?,
            i32::MAX as usize
        );

        assert!(matches!(
            read_bin_count(&mut io::empty()),
            Err(ReadError::Io(e)) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            read_bin_count(&mut &[0xff, 0xff, 0xff, 0xff][..]),
            Err(ReadError::InvalidBinCount(_))
        ));

        Ok(())
    }
}
