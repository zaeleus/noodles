use std::{
    io::{self, Write},
    num::NonZero,
};

use super::{Decoder, Encoder};

const MAX_SYMBOL_COUNT: usize = 1 << 8;

#[derive(Clone, Debug)]
pub struct Model {
    symbols: Vec<u8>,
    frequencies: Vec<u16>,
    total_freq: u32,
}

impl Model {
    pub fn new(symbol_count: NonZero<usize>) -> Self {
        let len = symbol_count.get();

        assert!(len <= MAX_SYMBOL_COUNT);

        // SAFETY: `i` <= `u8::MAX`.
        let symbols = (0..len).map(|i| i as u8).collect();

        let frequencies = vec![1; len];

        Self {
            symbols,
            frequencies,
            total_freq: len as u32,
        }
    }

    pub fn decode(&mut self, src: &mut &[u8], decoder: &mut Decoder) -> io::Result<u8> {
        let freq = decoder.get_freq(self.total_freq);

        let mut acc = 0;
        let mut x = 0;

        while acc + u32::from(self.frequencies[x]) <= freq {
            acc += u32::from(self.frequencies[x]);
            x += 1;
        }

        decoder.decode(src, acc, u32::from(self.frequencies[x]))?;

        self.frequencies[x] += 16;
        self.total_freq += 16;

        if self.total_freq > (1 << 16) - 17 {
            self.renormalize();
        }

        let sym = self.symbols[x];

        if x > 0 && self.frequencies[x] > self.frequencies[x - 1] {
            self.frequencies.swap(x, x - 1);
            self.symbols.swap(x, x - 1);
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
