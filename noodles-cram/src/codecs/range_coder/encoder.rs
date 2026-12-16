use std::{
    io::{self, Write},
    num::NonZero,
};

const BUF_SIZE: usize = 64;

#[derive(Debug)]
pub struct Encoder {
    range: u32,
    low: u64,
    cache: u8,
    ff_num: u32,
    buf: [u8; BUF_SIZE],
    pos: usize,
}

impl Encoder {
    pub fn encode<W>(
        &mut self,
        writer: &mut W,
        sym_low: u32,
        sym_freq: u32,
        tot_freq: NonZero<u32>,
    ) -> io::Result<()>
    where
        W: Write,
    {
        self.range /= tot_freq;
        self.low += u64::from(sym_low * self.range);

        self.range *= sym_freq;

        while self.range < (1 << 24) {
            self.range <<= 8;
            self.shift_low(writer)?;
        }

        Ok(())
    }

    fn shift_low<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: Write,
    {
        let low = self.low as u32;
        let carry = (self.low >> 32) as u8;

        if low < 0xff000000 || carry != 0 {
            let b = self.cache.wrapping_add(carry);
            self.write_u8(writer, b)?;

            if self.ff_num > 0 {
                let b = carry.wrapping_sub(1);

                while self.ff_num > 0 {
                    self.write_u8(writer, b)?;
                    self.ff_num -= 1;
                }
            }

            self.cache = (low >> 24) as u8;
        } else {
            self.ff_num += 1;
        }

        self.low = u64::from(low << 8);

        Ok(())
    }

    pub fn finish<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: Write,
    {
        for _ in 0..=4 {
            self.shift_low(writer)?;
        }

        if self.pos > 0 {
            writer.write_all(&self.buf[..self.pos])?;
            self.pos = 0;
        }

        Ok(())
    }

    fn write_u8<W>(&mut self, writer: &mut W, b: u8) -> io::Result<()>
    where
        W: Write,
    {
        if self.pos == BUF_SIZE {
            writer.write_all(&self.buf)?;
            self.pos = 0;
        }

        self.buf[self.pos] = b;
        self.pos += 1;

        Ok(())
    }
}

impl Default for Encoder {
    fn default() -> Self {
        Self {
            range: u32::MAX,
            low: 0,
            cache: 0,
            ff_num: 0,
            buf: [0; BUF_SIZE],
            pos: 0,
        }
    }
}
