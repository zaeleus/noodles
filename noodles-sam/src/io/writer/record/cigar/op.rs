mod kind;

use lexical_core::FormattedSize;

use crate::alignment::record::cigar::Op;

pub(super) const MAX_ENCODED_SIZE: usize = usize::FORMATTED_SIZE + size_of::<u8>();

pub(super) fn encode_op(dst: &mut [u8], op: Op) -> usize {
    let len = lexical_core::write(op.len(), dst).len();
    dst[len] = kind::encode(op.kind());
    len + size_of::<u8>()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment::record::cigar::op::Kind;

    #[test]
    fn test_encode_op() {
        let mut buf = [0; MAX_ENCODED_SIZE];

        let len = encode_op(&mut buf, Op::new(Kind::Match, 1));
        assert_eq!(&buf[..len], b"1M");

        let len = encode_op(&mut buf, Op::new(Kind::Match, 1 << 28));
        assert_eq!(&buf[..len], b"268435456M");
    }
}
