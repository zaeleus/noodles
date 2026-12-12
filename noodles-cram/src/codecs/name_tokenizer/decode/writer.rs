use std::io;

use lexical_core::FormattedSize;

pub(super) struct Writer<'a> {
    dst: &'a mut [u8],
    pos: usize,
}

impl<'a> Writer<'a> {
    pub(super) fn new(dst: &'a mut [u8]) -> Self {
        Self { dst, pos: 0 }
    }

    pub(super) fn position(&self) -> usize {
        self.pos
    }

    pub(super) fn is_full(&self) -> bool {
        self.pos == self.dst.len()
    }

    pub(super) fn write_u8(&mut self, n: u8) -> io::Result<()> {
        let d = self.dst.get_mut(self.pos).ok_or_else(write_zero)?;
        *d = n;
        self.pos += 1;
        Ok(())
    }

    pub(super) fn write_string(&mut self, src: &[u8]) -> io::Result<()> {
        let end = self.pos.checked_add(src.len()).ok_or_else(write_zero)?;
        let dst = self.dst.get_mut(self.pos..end).ok_or_else(write_zero)?;

        dst.copy_from_slice(src);

        self.pos = end;

        Ok(())
    }

    pub(super) fn write_digits(&mut self, n: u32) -> io::Result<()> {
        let mut unfilled = &mut self.dst[self.pos..];
        let remaining = unfilled.len();
        write_digits(&mut unfilled, n)?;
        self.pos += remaining - unfilled.len();
        Ok(())
    }

    pub(super) fn write_padded_digits(&mut self, n: u32, width: u8) -> io::Result<()> {
        let mut unfilled = &mut self.dst[self.pos..];
        let remaining = unfilled.len();
        write_padded_digits(&mut unfilled, n, width)?;
        self.pos += remaining - unfilled.len();
        Ok(())
    }

    pub(super) fn copy_within(&mut self, start: usize, len: usize) -> io::Result<()> {
        let end = self.pos.checked_add(len).ok_or_else(write_zero)?;

        if end > self.dst.len() {
            return Err(write_zero());
        }

        self.dst.copy_within(start..start + len, self.pos);

        self.pos = end;

        Ok(())
    }
}

fn write_string(dst: &mut &mut [u8], src: &[u8]) -> io::Result<()> {
    let buf = dst.split_off_mut(..src.len()).ok_or_else(write_zero)?;
    buf.copy_from_slice(src);
    Ok(())
}

fn write_digits(dst: &mut &mut [u8], n: u32) -> io::Result<()> {
    if dst.len() >= u32::FORMATTED_SIZE_DECIMAL {
        let len = lexical_core::write(n, dst).len();
        dst.split_off_mut(..len).unwrap();
        Ok(())
    } else {
        let mut buf = [0; u32::FORMATTED_SIZE_DECIMAL];
        let s = lexical_core::write(n, &mut buf);
        write_string(dst, s)
    }
}

fn write_padded_digits(dst: &mut &mut [u8], n: u32, width: u8) -> io::Result<()> {
    const ZERO: u8 = b'0';

    let mut buf = [0; u32::FORMATTED_SIZE_DECIMAL];
    let s = lexical_core::write(n, &mut buf);

    let len = s.len().max(usize::from(width));
    let d = dst.split_off_mut(..len).ok_or_else(write_zero)?;

    let pad = len - s.len();

    if pad > 0 {
        d[..pad].fill(ZERO);
    }

    d[pad..].copy_from_slice(s);

    Ok(())
}

fn write_zero() -> io::Error {
    io::Error::from(io::ErrorKind::WriteZero)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_digits() -> io::Result<()> {
        fn t(n: u32, expected: &[u8]) -> io::Result<()> {
            let mut dst = [0; u32::FORMATTED_SIZE_DECIMAL];
            let mut buf = &mut dst[..];
            write_digits(&mut buf, n)?;
            let len = u32::FORMATTED_SIZE_DECIMAL - buf.len();
            assert_eq!(&dst[..len], expected);

            let mut dst = vec![0; expected.len()];
            let mut buf = &mut dst[..];
            write_digits(&mut buf, n)?;
            assert!(buf.is_empty());
            assert_eq!(dst, expected);

            Ok(())
        }

        t(0, b"0")?;
        t(8, b"8")?;
        t(13, b"13")?;
        t(u32::MAX, b"4294967295")?;

        let mut dst = [0; 1];
        assert!(matches!(
            write_digits(&mut &mut dst[..], 13),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        Ok(())
    }

    #[test]
    fn test_write_padded_digits() -> io::Result<()> {
        fn t(n: u32, width: u8, expected: &[u8]) -> io::Result<()> {
            let mut dst = vec![0; expected.len()];
            let mut buf = &mut dst[..];
            write_padded_digits(&mut buf, n, width)?;
            assert!(buf.is_empty());
            assert_eq!(dst, expected);
            Ok(())
        }

        t(0, 0, b"0")?;
        t(0, 3, b"000")?;
        t(8, 3, b"008")?;
        t(10946, 3, b"10946")?;
        t(u32::MAX, 10, b"4294967295")?;

        // failed for padding
        let mut dst = [0; 1];
        assert!(matches!(
            write_padded_digits(&mut &mut dst[..], 8, 3),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        // failed for digits
        let mut dst = [0; 2];
        assert!(matches!(
            write_padded_digits(&mut &mut dst[..], 8, 3),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        Ok(())
    }
}
