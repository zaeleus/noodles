use std::io;

/// Alignment record quality scores.
pub trait QualityScores {
    /// Returns whether there are any scores.
    fn is_empty(&self) -> bool;

    /// Returns the number of scores.
    fn len(&self) -> usize;

    /// Returns an iterator over scores.
    ///
    /// Yields normalized phred values; implementations strip any encoding offset.
    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_>;

    #[doc(hidden)]
    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        dst.clear();
        dst.reserve(self.len());

        for result in self.iter() {
            let score = result?;
            dst.push(score);
        }

        Ok(())
    }
}

impl<'a> IntoIterator for &'a dyn QualityScores {
    type Item = io::Result<u8>;
    type IntoIter = Box<dyn Iterator<Item = Self::Item> + 'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl QualityScores for Box<dyn QualityScores + '_> {
    fn is_empty(&self) -> bool {
        (**self).is_empty()
    }

    fn len(&self) -> usize {
        (**self).len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        (**self).iter()
    }

    fn try_clone_into_vec(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        (**self).try_clone_into_vec(dst)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_into_iter() -> io::Result<()> {
        struct T(Vec<u8>);

        impl QualityScores for T {
            fn is_empty(&self) -> bool {
                self.0.is_empty()
            }

            fn len(&self) -> usize {
                self.0.len()
            }

            fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
                Box::new(self.0.iter().copied().map(Ok))
            }
        }

        let quality_scores: &dyn QualityScores = &T(vec![45, 35, 43, 50]);

        assert_eq!(
            quality_scores.into_iter().collect::<io::Result<Vec<_>>>()?,
            [45, 35, 43, 50]
        );

        Ok(())
    }
}
