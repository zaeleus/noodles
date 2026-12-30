use std::ops::{Range, RangeFrom};

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct Bounds {
    pub(crate) name_end: usize,
    pub(crate) flags_end: usize,
    pub(crate) reference_sequence_name_end: usize,
    pub(crate) alignment_start_end: usize,
    pub(crate) mapping_quality_end: usize,
    pub(crate) cigar_end: usize,
    pub(crate) mate_reference_sequence_name_end: usize,
    pub(crate) mate_alignment_start_end: usize,
    pub(crate) template_length_end: usize,
    pub(crate) sequence_end: usize,
    pub(crate) quality_scores_end: usize,
}

impl Bounds {
    pub fn name_range(&self) -> Range<usize> {
        0..self.name_end
    }

    pub fn flags_range(&self) -> Range<usize> {
        (self.name_end + 1)..self.flags_end
    }

    pub fn reference_sequence_name_range(&self) -> Range<usize> {
        (self.flags_end + 1)..self.reference_sequence_name_end
    }

    pub fn alignment_start_range(&self) -> Range<usize> {
        (self.reference_sequence_name_end + 1)..self.alignment_start_end
    }

    pub fn mapping_quality_range(&self) -> Range<usize> {
        (self.alignment_start_end + 1)..self.mapping_quality_end
    }

    pub fn cigar_range(&self) -> Range<usize> {
        (self.mapping_quality_end + 1)..self.cigar_end
    }

    pub fn mate_reference_sequence_name_range(&self) -> Range<usize> {
        (self.cigar_end + 1)..self.mate_reference_sequence_name_end
    }

    pub fn mate_alignment_start_range(&self) -> Range<usize> {
        (self.mate_reference_sequence_name_end + 1)..self.mate_alignment_start_end
    }

    pub fn template_length_range(&self) -> Range<usize> {
        (self.mate_alignment_start_end + 1)..self.template_length_end
    }

    pub fn sequence_range(&self) -> Range<usize> {
        (self.template_length_end + 1)..self.sequence_end
    }

    pub fn quality_scores_range(&self) -> Range<usize> {
        (self.sequence_end + 1)..self.quality_scores_end
    }

    pub fn data_range(&self) -> RangeFrom<usize> {
        (self.quality_scores_end + 1)..
    }
}

impl Default for Bounds {
    fn default() -> Self {
        Self {
            name_end: 1,
            flags_end: 3,
            reference_sequence_name_end: 5,
            alignment_start_end: 7,
            mapping_quality_end: 11,
            cigar_end: 13,
            mate_reference_sequence_name_end: 15,
            mate_alignment_start_end: 17,
            template_length_end: 19,
            sequence_end: 21,
            quality_scores_end: 23,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ranges() {
        let bounds = Bounds::default();
        assert_eq!(bounds.name_range(), 0..1);
        assert_eq!(bounds.flags_range(), 2..3);
        assert_eq!(bounds.reference_sequence_name_range(), 4..5);
        assert_eq!(bounds.alignment_start_range(), 6..7);
        assert_eq!(bounds.mapping_quality_range(), 8..11);
        assert_eq!(bounds.cigar_range(), 12..13);
        assert_eq!(bounds.mate_reference_sequence_name_range(), 14..15);
        assert_eq!(bounds.mate_alignment_start_range(), 16..17);
        assert_eq!(bounds.template_length_range(), 18..19);
        assert_eq!(bounds.sequence_range(), 20..21);
        assert_eq!(bounds.quality_scores_range(), 22..23);
        assert_eq!(bounds.data_range(), 24..);
    }
}
