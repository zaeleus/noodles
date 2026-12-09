pub(crate) mod block;
pub mod compression_header;
pub mod header;
pub mod slice;

use std::{
    io::{self, Read},
    iter,
};

use self::{block::read_block_as, header::read_header};
pub use self::{compression_header::read_compression_header, slice::Slice, slice::read_slice};
use crate::container::{CompressionHeader, Header};

/// A CRAM container.
#[derive(Default)]
pub struct Container {
    pub(crate) header: Header,
    pub(crate) src: Vec<u8>,
}

impl Container {
    /// Returns the header.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns the compression header.
    pub fn compression_header(&self) -> io::Result<CompressionHeader> {
        let end = self
            .header
            .landmarks
            .first()
            .copied()
            .unwrap_or(self.src.len());

        let mut src = self.src.get(..end).ok_or_else(invalid_landmarks)?;

        read_compression_header(&mut src)
    }

    /// Returns the iterator over slices.
    pub fn slices(&self) -> impl Iterator<Item = io::Result<Slice<'_>>> + '_ {
        let landmarks = &self.header.landmarks;
        let mut i = 0;

        iter::from_fn(move || {
            if i < landmarks.len() {
                let start = landmarks[i];
                i += 1;
                let end = landmarks.get(i).copied().unwrap_or(self.src.len());
                let result = self
                    .src
                    .get(start..end)
                    .ok_or_else(invalid_landmarks)
                    .and_then(|mut src| read_slice(&mut src));
                Some(result)
            } else {
                None
            }
        })
    }
}

fn invalid_landmarks() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid landmarks")
}

pub fn read_container<R>(reader: &mut R, container: &mut Container) -> io::Result<usize>
where
    R: Read,
{
    match read_header(reader, &mut container.header)? {
        0 => Ok(0),
        len => {
            container.src.resize(len, 0);
            reader.read_exact(&mut container.src)?;
            Ok(len)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_compression_header_and_slices_with_invalid_landmarks() {
        fn build(landmarks: Vec<usize>) -> Container {
            Container {
                header: Header {
                    landmarks,
                    ..Default::default()
                },
                src: vec![0; 4],
            }
        }

        // A landmark past the end of the container data.
        let container = build(vec![100]);
        assert!(matches!(
            container.compression_header(),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));
        assert!(matches!(
            container.slices().next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));

        // Decreasing landmarks.
        let container = build(vec![2, 1]);
        assert!(matches!(
            container.slices().next(),
            Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
        ));
    }
}
