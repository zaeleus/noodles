mod header;
mod order_0;
mod order_1;
mod symbol;

use std::io::{self, Write};

use self::{header::write_header, symbol::Symbol};
use super::{Order, STATE_COUNT};
use crate::io::writer::num::write_u32_le;

/// A rANS 4x8 encoder.
///
/// The encoder keeps its buffers and tables between calls to [`Self::encode`].
#[derive(Default)]
pub struct Encoder {
    buf: Vec<u8>,
    dst: Vec<u8>,
    tables: Option<order_1::Tables>,
}

impl Encoder {
    /// Encodes a buffer as a rANS 4x8 stream.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_cram::codecs::rans_4x8::{Encoder, Order, decode};
    ///
    /// let mut encoder = Encoder::default();
    /// let src = encoder.encode(Order::Zero, b"noodles")?;
    /// assert_eq!(decode(src)?, b"noodles");
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn encode(&mut self, order: Order, src: &[u8]) -> io::Result<&[u8]> {
        match order {
            Order::Zero => order_0::encode(src, &mut self.buf, &mut self.dst)?,
            Order::One if src.len() < STATE_COUNT => {
                order_0::encode(src, &mut self.buf, &mut self.dst)?
            }
            Order::One => {
                let tables = self.tables.get_or_insert_with(order_1::Tables::new);
                order_1::encode(src, tables, &mut self.buf, &mut self.dst)?;
            }
        }

        Ok(&self.dst)
    }
}

fn write_states<W>(writer: &mut W, states: &[u32; STATE_COUNT]) -> io::Result<()>
where
    W: Write,
{
    for state in states {
        write_u32_le(writer, *state)?;
    }

    Ok(())
}

fn states_renormalize(
    states: &mut [u32; STATE_COUNT],
    upper_bounds: [u32; STATE_COUNT],
    dst: &mut [u8; 8],
) -> usize {
    let mut i = 0;

    for (state, upper_bound) in states.iter_mut().rev().zip(upper_bounds.into_iter().rev()) {
        dst[i] = *state as u8;
        let n = usize::from(*state >= upper_bound);
        *state >>= n * 8;
        i += n;

        if *state >= upper_bound {
            dst[i] = *state as u8;
            *state >>= 8;
            i += 1;
        }
    }

    i
}

fn state_renormalize(mut s: u32, upper_bound: u32, dst: &mut [u8]) -> (u32, usize) {
    let mut i = 0;

    while s >= upper_bound {
        dst[i] = (s & 0xff) as u8;
        s >>= 8;
        i += 1;
    }

    (s, i)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode_with_order_0() -> io::Result<()> {
        let mut encoder = Encoder::default();
        let data = b"noodles";
        let actual = encoder.encode(Order::Zero, data)?;

        let expected = [
            0x00, 0x25, 0x00, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0x64, 0x82, 0x49, 0x65, 0x00,
            0x82, 0x49, 0x6c, 0x82, 0x49, 0x6e, 0x82, 0x49, 0x6f, 0x00, 0x84, 0x92, 0x73, 0x82,
            0x49, 0x00, 0xe2, 0x06, 0x83, 0x18, 0x74, 0x7b, 0x41, 0x0c, 0x2b, 0xa9, 0x41, 0x0c,
            0x25, 0x31, 0x80, 0x03,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_encode_with_order_1() -> io::Result<()> {
        let mut encoder = Encoder::default();
        let data = b"noodles";
        let actual = encoder.encode(Order::One, data)?;

        let expected = [
            0x01, 0x3b, 0x00, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0x00, 0x64, 0x83, 0xff, 0x6e,
            0x83, 0xff, 0x6f, 0x00, 0x88, 0x01, 0x00, 0x64, 0x6c, 0x8f, 0xff, 0x00, 0x65, 0x00,
            0x73, 0x8f, 0xff, 0x00, 0x6c, 0x65, 0x8f, 0xff, 0x00, 0x6e, 0x6f, 0x8f, 0xff, 0x00,
            0x6f, 0x00, 0x64, 0x87, 0xff, 0x6f, 0x88, 0x00, 0x00, 0x00, 0x07, 0x84, 0x00, 0x02,
            0x00, 0xe8, 0xff, 0x00, 0x00, 0xe8, 0xff, 0x00, 0x10, 0xe0, 0x00, 0x02,
        ];

        assert_eq!(actual, expected);

        Ok(())
    }
}
