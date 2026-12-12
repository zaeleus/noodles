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

    pub(super) fn remaining(&self) -> usize {
        self.dst.len() - self.pos
    }

    pub(super) fn write_u8(&mut self, n: u8) -> io::Result<()> {
        let d = self.dst.get_mut(self.pos).ok_or_else(write_zero)?;
        *d = n;
        self.pos += 1;
        Ok(())
    }

    pub(super) fn write_string(&mut self, src: &[u8]) -> io::Result<()> {
        let len = src.len();

        if len > self.remaining() {
            return Err(write_zero());
        }

        let end = self.pos + len;
        self.dst[self.pos..end].copy_from_slice(src);

        self.pos = end;

        Ok(())
    }

    pub(super) fn write_digits(&mut self, n: u32) -> io::Result<()> {
        if self.remaining() >= u32::FORMATTED_SIZE_DECIMAL {
            let len = lexical_core::write(n, &mut self.dst[self.pos..]).len();
            self.pos += len;
            Ok(())
        } else {
            let mut buf = [0; u32::FORMATTED_SIZE_DECIMAL];
            let s = lexical_core::write(n, &mut buf);
            self.write_string(s)
        }
    }

    pub(super) fn write_padded_digits(&mut self, n: u32, width: u8) -> io::Result<()> {
        const ZERO: u8 = b'0';

        let mut buf = [0; u32::FORMATTED_SIZE_DECIMAL];
        let s = lexical_core::write(n, &mut buf);

        let len = s.len().max(usize::from(width));

        if len > self.remaining() {
            return Err(write_zero());
        }

        let pad = len - s.len();
        let end = self.pos + len;
        let dst = &mut self.dst[self.pos..end];

        if pad > 0 {
            dst[..pad].fill(ZERO);
        }

        dst[pad..].copy_from_slice(s);

        self.pos = end;

        Ok(())
    }

    pub(super) fn copy_within(&mut self, start: usize, len: usize) -> io::Result<()> {
        if len > self.remaining() {
            return Err(write_zero());
        }

        self.dst.copy_within(start..start + len, self.pos);

        self.pos += len;

        Ok(())
    }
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
            let mut writer = Writer::new(&mut dst);
            writer.write_digits(n)?;
            let len = writer.position();
            assert_eq!(&dst[..len], expected);

            let mut dst = vec![0; expected.len()];
            let mut writer = Writer::new(&mut dst);
            writer.write_digits(n)?;
            assert_eq!(writer.remaining(), 0);
            assert_eq!(dst, expected);

            Ok(())
        }

        t(0, b"0")?;
        t(8, b"8")?;
        t(13, b"13")?;
        t(u32::MAX, b"4294967295")?;

        let mut dst = [0; 1];
        let mut writer = Writer::new(&mut dst);
        assert!(matches!(
            writer.write_digits(13),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        Ok(())
    }

    #[test]
    fn test_write_padded_digits() -> io::Result<()> {
        fn t(n: u32, width: u8, expected: &[u8]) -> io::Result<()> {
            let mut dst = vec![0; expected.len()];
            let mut writer = Writer::new(&mut dst);
            writer.write_padded_digits(n, width)?;
            assert_eq!(writer.remaining(), 0);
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
        let mut writer = Writer::new(&mut dst);
        assert!(matches!(
            writer.write_padded_digits(8, 3),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        // failed for digits
        let mut dst = [0; 2];
        let mut writer = Writer::new(&mut dst);
        assert!(matches!(
            writer.write_padded_digits(8, 3),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        Ok(())
    }
}
