use std::{io, num::NonZero};

#[derive(Debug)]
pub struct Decoder {
    range: u32,
    code: u32,
}

impl Decoder {
    pub fn new(src: &mut &[u8]) -> io::Result<Self> {
        // Discard first byte.
        read_u8(src)?;

        let code = read_u32_be(src)?;

        Ok(Self {
            range: u32::MAX,
            code,
        })
    }

    pub fn code(&self) -> u32 {
        self.code
    }

    pub fn scale_range(&mut self, tot_freq: NonZero<u32>) -> u32 {
        self.range /= tot_freq;
        self.range
    }

    pub fn update(&mut self, src: &mut &[u8], code: u32, range: u32) -> io::Result<()> {
        self.code = code;
        self.range = range;

        while self.range < (1 << 24) {
            self.range <<= 8;
            let b = read_u8(src).map(u32::from)?;
            self.code = (self.code << 8) | b;
        }

        Ok(())
    }
}

fn read_u8(src: &mut &[u8]) -> io::Result<u8> {
    src.split_off_first()
        .copied()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_u32_be(src: &mut &[u8]) -> io::Result<u32> {
    let (buf, rest) = src
        .split_first_chunk()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    *src = rest;

    Ok(u32::from_be_bytes(*buf))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_new() -> io::Result<()> {
        let src = [0x0d, 0x00, 0x00, 0x00, 0x08];
        let decoder = Decoder::new(&mut &src[..])?;
        assert_eq!(decoder.code, 8);

        assert!(matches!(
            Decoder::new(&mut &[][..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
