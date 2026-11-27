mod header;
mod order_0;
mod order_1;

use std::io;

use self::header::read_header;
use super::{LOWER_BOUND, Order, STATE_COUNT};
use crate::io::reader::num::read_u32_le;

pub fn decode(mut src: &[u8]) -> io::Result<Vec<u8>> {
    let (order, _, uncompressed_size) = read_header(&mut src)?;

    let mut dst = vec![0; uncompressed_size];

    match order {
        Order::Zero => order_0::decode(src, &mut dst)?,
        Order::One => order_1::decode(src, &mut dst)?,
    }

    Ok(dst)
}

fn read_states(src: &mut &[u8]) -> io::Result<[u32; STATE_COUNT]> {
    let mut states = [0; STATE_COUNT];

    for state in &mut states {
        let s = read_u32_le(src)?;

        if s < LOWER_BOUND {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid state"));
        }

        *state = s;
    }

    Ok(states)
}

pub fn state_cumulative_frequency(s: u32) -> u16 {
    (s & 0x0fff) as u16
}

pub fn states_renormalize(states: &mut [u32; STATE_COUNT], src: &mut &[u8]) -> io::Result<()> {
    if let Some(buf) = src.first_chunk::<8>() {
        let mut i = 0;

        for state in states.iter_mut() {
            let next_state = (*state << 8) | u32::from(buf[i]);
            let n = usize::from(*state < LOWER_BOUND);
            *state = [*state, next_state][n];
            i += n;

            if *state < LOWER_BOUND {
                *state = (*state << 8) | u32::from(buf[i]);
                i += 1;

                if *state < LOWER_BOUND {
                    *src = &src[i..];
                    return states_renormalize_generic(states, src);
                }
            }
        }

        *src = &src[i..];
    } else {
        states_renormalize_generic(states, src)?;
    }

    Ok(())
}

fn states_renormalize_generic(states: &mut [u32; STATE_COUNT], src: &mut &[u8]) -> io::Result<()> {
    for state in states {
        *state = state_renormalize(*state, src)?;
    }

    Ok(())
}

pub fn state_renormalize(mut s: u32, src: &mut &[u8]) -> io::Result<u32> {
    while s < LOWER_BOUND {
        let b = read_u8(src).map(u32::from)?;
        s = (s << 8) | b;
    }

    Ok(s)
}

fn read_u8(src: &mut &[u8]) -> io::Result<u8> {
    src.split_off_first()
        .copied()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_states() -> io::Result<()> {
        let src = [
            0x05, 0x00, 0x80, 0x00, // states[0]
            0x08, 0x00, 0x80, 0x00, // states[1]
            0x0d, 0x00, 0x80, 0x00, // states[2]
            0x15, 0x00, 0x80, 0x00, // states[3]
        ];

        assert_eq!(
            read_states(&mut &src[..])?,
            [0x00800005, 0x00800008, 0x0080000d, 0x00800015]
        );

        let src = [
            0x05, 0x00, 0x00, 0x00, // states[0] = 5
            0x08, 0x00, 0x80, 0x00, // states[1]
            0x0d, 0x00, 0x80, 0x00, // states[2]
            0x15, 0x00, 0x80, 0x00, // states[3]
        ];

        assert!(matches!(
            read_states(&mut &src[..]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_decode_with_order_0() -> io::Result<()> {
        let expected = b"noodles";

        let src = [
            0x00, 0x25, 0x00, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0x64, 0x82, 0x49, 0x65, 0x00,
            0x82, 0x49, 0x6c, 0x82, 0x49, 0x6e, 0x82, 0x49, 0x6f, 0x00, 0x84, 0x92, 0x73, 0x82,
            0x49, 0x00, 0xe2, 0x06, 0x83, 0x18, 0x74, 0x7b, 0x41, 0x0c, 0x2b, 0xa9, 0x41, 0x0c,
            0x25, 0x31, 0x80, 0x03,
        ];

        let actual = decode(&src)?;
        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_decode_with_order_1() -> io::Result<()> {
        let expected = b"noodles";

        let src = [
            0x01, 0x3b, 0x00, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0x00, 0x64, 0x84, 0x00, 0x6e,
            0x84, 0x00, 0x6f, 0x00, 0x87, 0xff, 0x00, 0x64, 0x6c, 0x8f, 0xff, 0x00, 0x65, 0x00,
            0x73, 0x8f, 0xff, 0x00, 0x6c, 0x65, 0x8f, 0xff, 0x00, 0x6e, 0x6f, 0x8f, 0xff, 0x00,
            0x6f, 0x00, 0x64, 0x87, 0xff, 0x6f, 0x88, 0x00, 0x00, 0x00, 0x00, 0x04, 0x00, 0x02,
            0x02, 0x28, 0x00, 0x01, 0x02, 0x28, 0x00, 0x01, 0x02, 0x60, 0x00, 0x02,
        ];

        let actual = decode(&src)?;
        assert_eq!(actual, expected);

        Ok(())
    }
}
