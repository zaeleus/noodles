use std::{
    io::{self, Write},
    num::NonZero,
};

use super::{Decoder, Encoder};

const MAX_SYMBOL_COUNT: usize = 1 << 8;
const CHUNK_SIZE: usize = 16;

#[derive(Clone, Debug)]
pub struct Model<const N: usize, const C: usize = 0> {
    frequencies: [u16; N],
    chunk_sums: [u16; C],
    symbols: [u8; N],
    total_freq: NonZero<u32>,
}

impl<const N: usize, const C: usize> Model<N, C> {
    pub fn new(symbol_count: NonZero<usize>) -> Self {
        assert!(N <= MAX_SYMBOL_COUNT);
        assert!(C == 0 || C * CHUNK_SIZE == N);

        let len = symbol_count.get();

        assert!(len <= N);

        let mut frequencies = [0; N];
        let mut chunk_sums = [0; C];
        let mut symbols = [0; N];

        for i in 0..len {
            frequencies[i] = 1;
            symbols[i] = i as u8; // SAFETY: `i <= u8::MAX`.

            if C > 0 {
                chunk_sums[i / CHUNK_SIZE] += 1;
            }
        }

        // SAFETY: `0 < len <= MAX_SYMBOL_COUNT`.
        let total_freq = NonZero::new(len as u32).unwrap();

        Self {
            frequencies,
            chunk_sums,
            symbols,
            total_freq,
        }
    }

    pub fn decode(&mut self, src: &mut &[u8], decoder: &mut Decoder) -> io::Result<u8> {
        let scaled_range = decoder.scale_range(self.total_freq);
        let code = decoder.code();

        let (i, code, symbol_range) = self.find_symbol(code, scaled_range)?;

        decoder.update(src, code, symbol_range)?;

        let sym = self.symbols[i];

        self.update_frequency(i);

        Ok(sym)
    }

    fn find_symbol(&self, code: u32, scaled_range: u32) -> io::Result<(usize, u32, u32)> {
        if C == 0 {
            return find_symbol(&self.frequencies, code, scaled_range);
        }

        let first_symbol_range = u32::from(self.frequencies[0]) * scaled_range;

        if code < first_symbol_range {
            return Ok((0, code, first_symbol_range));
        }

        let (j, code, _) = find_symbol(&self.chunk_sums, code, scaled_range)?;

        let start = j * CHUNK_SIZE;
        let end = start + CHUNK_SIZE;
        let (offset, code, symbol_range) =
            find_symbol(&self.frequencies[start..end], code, scaled_range)?;

        Ok((start + offset, code, symbol_range))
    }

    pub fn encode<W>(&mut self, writer: &mut W, encoder: &mut Encoder, sym: u8) -> io::Result<()>
    where
        W: Write,
    {
        let mut acc = 0;
        let mut i = 0;

        for (&s, &f) in self.symbols.iter().zip(&self.frequencies) {
            if s == sym {
                break;
            }

            acc += f;
            i += 1;
        }

        let sym_freq = u32::from(self.frequencies[i]);
        encoder.encode(writer, u32::from(acc), sym_freq, self.total_freq)?;

        self.update_frequency(i);

        Ok(())
    }

    fn update_frequency(&mut self, i: usize) {
        self.frequencies[i] += 16;
        self.total_freq = self.total_freq.saturating_add(16);

        if C > 0 {
            self.chunk_sums[i / CHUNK_SIZE] += 16;
        }

        if self.total_freq.get() > (1 << 16) - 17 {
            self.renormalize();
        }

        if i > 0 && self.frequencies[i] > self.frequencies[i - 1] {
            self.frequencies.swap(i, i - 1);
            self.symbols.swap(i, i - 1);

            if C > 0 && i.is_multiple_of(CHUNK_SIZE) {
                let j = i / CHUNK_SIZE;
                let delta = self.frequencies[i - 1] - self.frequencies[i];
                self.chunk_sums[j] -= delta;
                self.chunk_sums[j - 1] += delta;
            }
        }
    }

    fn renormalize(&mut self) {
        let mut total_freq = 0;

        if C > 0 {
            let (chunks, []) = self.frequencies.as_chunks_mut::<CHUNK_SIZE>() else {
                unreachable!();
            };

            for (chunk_sum, chunk) in self.chunk_sums.iter_mut().zip(chunks) {
                let mut sum = 0;

                for f in chunk {
                    *f -= *f / 2;
                    sum += *f;
                }

                *chunk_sum = sum;
                total_freq += u32::from(sum);
            }
        } else {
            for f in &mut self.frequencies {
                *f -= *f / 2;
                total_freq += u32::from(*f);
            }
        }

        // SAFETY: `total_freq > 0`.
        self.total_freq = NonZero::new(total_freq).unwrap();
    }
}

fn find_symbol(
    frequencies: &[u16],
    mut code: u32,
    scaled_range: u32,
) -> io::Result<(usize, u32, u32)> {
    for (i, &f) in frequencies.iter().enumerate() {
        let symbol_range = u32::from(f) * scaled_range;

        if code < symbol_range {
            return Ok((i, code, symbol_range));
        }

        code -= symbol_range;
    }

    Err(io::Error::from(io::ErrorKind::InvalidData))
}
