use std::ops::{Range, RangeFrom};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Bounds {
    pub reference_sequence_name_end: usize,
    pub variant_start_end: usize,
    pub ids_end: usize,
    pub reference_bases_end: usize,
    pub alternate_bases_end: usize,
    pub quality_score_end: usize,
    pub filters_end: usize,
    pub info_end: usize,
    pub samples_keys_end: usize,
}

impl Bounds {
    pub fn reference_sequence_name_range(&self) -> Range<usize> {
        0..self.reference_sequence_name_end
    }

    pub fn variant_start_range(&self) -> Range<usize> {
        (self.reference_sequence_name_end + 1)..self.variant_start_end
    }

    pub fn ids_range(&self) -> Range<usize> {
        (self.variant_start_end + 1)..self.ids_end
    }

    pub fn reference_bases_range(&self) -> Range<usize> {
        (self.ids_end + 1)..self.reference_bases_end
    }

    pub fn alternate_bases_range(&self) -> Range<usize> {
        (self.reference_bases_end + 1)..self.alternate_bases_end
    }

    pub fn quality_score_range(&self) -> Range<usize> {
        (self.alternate_bases_end + 1)..self.quality_score_end
    }

    pub fn filters_range(&self) -> Range<usize> {
        (self.quality_score_end + 1)..self.filters_end
    }

    pub fn info_range(&self) -> Range<usize> {
        (self.filters_end + 1)..self.info_end
    }

    pub fn samples_keys_range(&self) -> Range<usize> {
        let start = (self.info_end + 1).min(self.samples_keys_end);
        start..self.samples_keys_end
    }

    pub fn samples_values_range(&self) -> RangeFrom<usize> {
        (self.samples_keys_end + 1)..
    }
}

impl Default for Bounds {
    fn default() -> Self {
        Self {
            reference_sequence_name_end: 1,
            variant_start_end: 3,
            ids_end: 5,
            reference_bases_end: 7,
            alternate_bases_end: 9,
            quality_score_end: 11,
            filters_end: 13,
            info_end: 15,
            samples_keys_end: 15,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ranges() {
        let bounds = Bounds::default();
        assert_eq!(bounds.reference_sequence_name_range(), 0..1);
        assert_eq!(bounds.variant_start_range(), 2..3);
        assert_eq!(bounds.ids_range(), 4..5);
        assert_eq!(bounds.reference_bases_range(), 6..7);
        assert_eq!(bounds.alternate_bases_range(), 8..9);
        assert_eq!(bounds.quality_score_range(), 10..11);
        assert_eq!(bounds.filters_range(), 12..13);
        assert_eq!(bounds.info_range(), 14..15);
        assert_eq!(bounds.samples_keys_range(), 15..15);
        assert_eq!(bounds.samples_values_range(), 16..);
    }
}
