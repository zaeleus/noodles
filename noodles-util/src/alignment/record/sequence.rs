use noodles_bam as bam;
use noodles_sam as sam;

/// An alignment record sequence.
pub struct Sequence<'a>(Inner<'a>);

enum Inner<'a> {
    Sam(sam::record::Sequence<'a>),
    Bam(bam::record::Sequence<'a>),
    Cram(&'a sam::alignment::record_buf::Sequence),
}

impl<'a> Sequence<'a> {
    pub(super) fn sam(sequence: sam::record::Sequence<'a>) -> Self {
        Self(Inner::Sam(sequence))
    }

    pub(super) fn bam(sequence: bam::record::Sequence<'a>) -> Self {
        Self(Inner::Bam(sequence))
    }

    pub(super) fn cram(sequence: &'a sam::alignment::record_buf::Sequence) -> Self {
        Self(Inner::Cram(sequence))
    }
}

impl sam::alignment::record::Sequence for Sequence<'_> {
    fn is_empty(&self) -> bool {
        match &self.0 {
            Inner::Sam(sequence) => sequence.is_empty(),
            Inner::Bam(sequence) => sequence.is_empty(),
            Inner::Cram(sequence) => sequence.is_empty(),
        }
    }

    fn len(&self) -> usize {
        match &self.0 {
            Inner::Sam(sequence) => sequence.len(),
            Inner::Bam(sequence) => sequence.len(),
            Inner::Cram(sequence) => sequence.len(),
        }
    }

    fn get(&self, i: usize) -> Option<u8> {
        match &self.0 {
            Inner::Sam(sequence) => sequence.get(i),
            Inner::Bam(sequence) => sequence.get(i),
            Inner::Cram(sequence) => sequence.get(i),
        }
    }

    fn iter(&self) -> impl Iterator<Item = u8> + '_ {
        enum Iter<S, B, C> {
            Sam(S),
            Bam(B),
            Cram(C),
        }

        impl<S, B, C> Iterator for Iter<S, B, C>
        where
            S: Iterator<Item = u8>,
            B: Iterator<Item = u8>,
            C: Iterator<Item = u8>,
        {
            type Item = u8;

            fn next(&mut self) -> Option<Self::Item> {
                match self {
                    Iter::Sam(iter) => iter.next(),
                    Iter::Bam(iter) => iter.next(),
                    Iter::Cram(iter) => iter.next(),
                }
            }

            fn size_hint(&self) -> (usize, Option<usize>) {
                match self {
                    Iter::Sam(iter) => iter.size_hint(),
                    Iter::Bam(iter) => iter.size_hint(),
                    Iter::Cram(iter) => iter.size_hint(),
                }
            }
        }

        match &self.0 {
            Inner::Sam(sequence) => Iter::Sam(sam::alignment::record::Sequence::iter(sequence)),
            Inner::Bam(sequence) => Iter::Bam(sam::alignment::record::Sequence::iter(sequence)),
            Inner::Cram(sequence) => Iter::Cram(sam::alignment::record::Sequence::iter(sequence)),
        }
    }

    fn encoding(&self) -> Option<sam::alignment::record::sequence::Encoding<'_>> {
        match &self.0 {
            Inner::Sam(sequence) => sam::alignment::record::Sequence::encoding(sequence),
            Inner::Bam(sequence) => sam::alignment::record::Sequence::encoding(sequence),
            Inner::Cram(sequence) => sam::alignment::record::Sequence::encoding(sequence),
        }
    }
}
