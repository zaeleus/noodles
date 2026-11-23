use std::io;

use crate::io::BitReader;

#[derive(Clone, Debug, Eq, PartialEq)]
struct Level {
    bit_len: u32,
    first_code: u32,
    count: u32,
    offset: usize,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct CanonicalHuffmanDecoder {
    levels: Vec<Level>,
    symbols: Vec<i32>,
}

impl CanonicalHuffmanDecoder {
    pub fn new(alphabet: &[i32], bit_lens: &[u32]) -> Self {
        let mut pairs: Vec<_> = bit_lens
            .iter()
            .copied()
            .zip(alphabet.iter().copied())
            .collect();

        if pairs.is_empty() {
            return Self::default();
        }

        pairs.sort_unstable();

        let mut levels = Vec::new();
        let mut symbols = Vec::with_capacity(pairs.len());

        let mut code = 0;
        let (mut prev_bit_len, _) = pairs[0];
        let mut level_start = 0;
        let mut first_code = 0;

        for (i, &(bit_len, symbol)) in pairs.iter().enumerate() {
            if bit_len > prev_bit_len {
                levels.push(Level {
                    bit_len: prev_bit_len,
                    first_code,
                    count: (i - level_start) as u32,
                    offset: level_start,
                });

                code <<= bit_len - prev_bit_len;
                prev_bit_len = bit_len;
                level_start = i;
                first_code = code;
            }

            symbols.push(symbol);
            code += 1;
        }

        levels.push(Level {
            bit_len: prev_bit_len,
            first_code,
            count: (pairs.len() - level_start) as u32,
            offset: level_start,
        });

        Self { levels, symbols }
    }

    pub fn decode(&self, reader: &mut BitReader<'_>) -> io::Result<i32> {
        if self.symbols.len() == 1 {
            return Ok(self.symbols[0]);
        }

        let mut prev_len = 0;
        let mut input_code = 0;

        for level in &self.levels {
            let delta = level.bit_len - prev_len;
            input_code = (input_code << delta) | reader.read_u32(delta)?;

            if let Some(i) = input_code.checked_sub(level.first_code)
                && i < level.count
            {
                return Ok(self.symbols[level.offset + (i as usize)]);
            }

            prev_len = level.bit_len;
        }

        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "count not find symbol",
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        let symbols = [0x4e, 0x44, 0x4c];
        let bit_lens = [1, 2, 2];
        let decoder = CanonicalHuffmanDecoder::new(&symbols, &bit_lens);

        let data = [0b01011000];
        let mut reader = BitReader::new(&data[..]);

        assert_eq!(decoder.decode(&mut reader)?, 0x4e);
        assert_eq!(decoder.decode(&mut reader)?, 0x44);
        assert_eq!(decoder.decode(&mut reader)?, 0x4c);
        assert_eq!(decoder.decode(&mut reader)?, 0x4e);

        Ok(())
    }
}
