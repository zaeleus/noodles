use std::{
    io::{self, Write},
    num::NonZero,
};

use super::{Decoder, Encoder};

const MAX_SYMBOL_COUNT: usize = 1 << 8;

#[derive(Clone, Debug)]
pub struct Model<const N: usize> {
    frequencies: [u16; N],
    symbols: [u8; N],
    total_freq: u32,
}

impl<const N: usize> Model<N> {
    pub fn new(symbol_count: NonZero<usize>) -> Self {
        assert!(N <= MAX_SYMBOL_COUNT);

        let len = symbol_count.get();

        assert!(len <= N);

        let mut frequencies = [0; N];
        let mut symbols = [0; N];

        for i in 0..len {
            frequencies[i] = 1;
            symbols[i] = i as u8; // SAFETY: `i <= u8::MAX`.
        }

        Self {
            frequencies,
            symbols,
            total_freq: len as u32,
        }
    }

    pub fn decode(&mut self, src: &mut &[u8], decoder: &mut Decoder) -> io::Result<u8> {
        let scaled_range = decoder.scale_range(self.total_freq);
        let mut code = decoder.code();

        let mut i = 0;
        let mut symbol_range = 0;

        while i < N {
            symbol_range = u32::from(self.frequencies[i]) * scaled_range;

            if code < symbol_range {
                break;
            }

            code -= symbol_range;
            i += 1;
        }

        if i >= N {
            return Err(io::Error::from(io::ErrorKind::InvalidData));
        }

        decoder.update(src, code, symbol_range)?;

        self.frequencies[i] += 16;
        self.total_freq += 16;

        if self.total_freq > (1 << 16) - 17 {
            self.renormalize();
        }

        let sym = self.symbols[i];

        if i > 0 && self.frequencies[i] > self.frequencies[i - 1] {
            self.frequencies.swap(i, i - 1);
            self.symbols.swap(i, i - 1);
        }

        Ok(sym)
    }

    pub fn encode<W>(&mut self, writer: &mut W, encoder: &mut Encoder, sym: u8) -> io::Result<()>
    where
        W: Write,
    {
        let mut acc = 0;
        let mut x = 0;

        while self.symbols[x] != sym {
            acc += u32::from(self.frequencies[x]);
            x += 1;
        }

        let sym_freq = u32::from(self.frequencies[x]);
        encoder.encode(writer, acc, sym_freq, self.total_freq)?;

        self.frequencies[x] += 16;
        self.total_freq += 16;

        if self.total_freq > (1 << 16) - 17 {
            self.renormalize();
        }

        if x > 0 && self.frequencies[x] > self.frequencies[x - 1] {
            self.frequencies.swap(x, x - 1);
            self.symbols.swap(x, x - 1);
        }

        Ok(())
    }

    fn renormalize(&mut self) {
        let mut total_freq = 0;

        for freq in &mut self.frequencies {
            *freq -= *freq / 2;
            total_freq += u32::from(*freq);
        }

        self.total_freq = total_freq;
    }
}
