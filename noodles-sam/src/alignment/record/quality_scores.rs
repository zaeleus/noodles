use std::io;

#[doc(hidden)]
pub enum Encoding<'a> {
    Raw(&'a [u8]),
    Offset(&'a [u8], u8),
}

/// Alignment record quality scores.
pub trait QualityScores {
    /// Returns whether there are any scores.
    fn is_empty(&self) -> bool;

    /// Returns the number of scores.
    fn len(&self) -> usize;

    /// Returns an iterator over scores.
    fn iter(&self) -> impl Iterator<Item = io::Result<u8>> + '_;

    #[doc(hidden)]
    fn encoding(&self) -> Option<Encoding<'_>> {
        None
    }

    #[doc(hidden)]
    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        dst.clear();

        match self.encoding() {
            Some(Encoding::Raw(src)) => {
                dst.extend(src);
                Ok(())
            }
            Some(Encoding::Offset(src, offset)) => {
                if src.iter().all(|&b| b >= offset) {
                    dst.extend(src.iter().map(|&b| b - offset));
                    Ok(())
                } else {
                    Err(io::Error::new(io::ErrorKind::InvalidData, "invalid score"))
                }
            }
            None => {
                dst.reserve(self.len());

                for result in self.iter() {
                    let score = result?;
                    dst.push(score);
                }

                Ok(())
            }
        }
    }
}
