mod kind;

use std::io::{self, Write};

use lexical_core::FormattedSize;

use crate::alignment::record::cigar::Op;

const MAX_ENCODED_SIZE: usize = usize::FORMATTED_SIZE + size_of::<u8>();

pub(super) fn write_op<W>(writer: &mut W, op: Op) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; MAX_ENCODED_SIZE];
    let len = encode_op(&mut dst, op);
    writer.write_all(&dst[..len])
}

fn encode_op(dst: &mut [u8], op: Op) -> usize {
    let len = lexical_core::write(op.len(), dst).len();
    dst[len] = kind::encode(op.kind());
    len + size_of::<u8>()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment::record::cigar::op::Kind;

    #[test]
    fn test_write_op() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        write_op(&mut buf, Op::new(Kind::Match, 1))?;
        assert_eq!(buf, b"1M");

        buf.clear();
        write_op(&mut buf, Op::new(Kind::Match, 1 << 28))?;
        assert_eq!(buf, b"268435456M");

        Ok(())
    }
}
