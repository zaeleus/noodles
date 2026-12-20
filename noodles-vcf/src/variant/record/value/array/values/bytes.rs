use std::{io, iter};

pub(super) fn int_iter<const N: usize>(
    mut src: &[u8],
) -> impl Iterator<Item = io::Result<Option<i32>>> {
    const INT8_MISSING: i8 = i8::MIN;
    const INT8_END_OF_VECTOR: i8 = i8::MIN + 1;
    const INT8_MIN_VALUE: i8 = i8::MIN + 8;
    const INT16_MISSING: i16 = i16::MIN;
    const INT16_END_OF_VECTOR: i16 = i16::MIN + 1;
    const INT16_MIN_VALUE: i16 = i16::MIN + 8;
    const INT32_MISSING: i32 = i32::MIN;
    const INT32_END_OF_VECTOR: i32 = i32::MIN + 1;
    const INT32_MIN_VALUE: i32 = i32::MIN + 8;

    iter::from_fn(move || {
        if src.is_empty() {
            return None;
        }

        let Some((buf, rest)) = src.split_first_chunk::<N>() else {
            src = &[];
            return Some(Err(io::Error::from(io::ErrorKind::InvalidData)));
        };

        let result = match *buf.as_slice() {
            [b0] => match b0 as i8 {
                INT8_MISSING => Some(Ok(None)),
                INT8_END_OF_VECTOR => None,
                n if n < INT8_MIN_VALUE => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
                n => Some(Ok(Some(i32::from(n)))),
            },
            [b0, b1] => match i16::from_le_bytes([b0, b1]) {
                INT16_MISSING => Some(Ok(None)),
                INT16_END_OF_VECTOR => None,
                n if n < INT16_MIN_VALUE => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
                n => Some(Ok(Some(i32::from(n)))),
            },
            [b0, b1, b2, b3] => match i32::from_le_bytes([b0, b1, b2, b3]) {
                INT32_MISSING => Some(Ok(None)),
                INT32_END_OF_VECTOR => None,
                n if n < INT32_MIN_VALUE => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
                n => Some(Ok(Some(n))),
            },
            _ => unreachable!(),
        };

        src = match result {
            Some(Ok(_)) => rest,
            Some(Err(_)) | None => &[],
        };

        result
    })
}

pub(super) fn float_iter(mut src: &[u8]) -> impl Iterator<Item = io::Result<Option<f32>>> {
    const MISSING: u32 = 0x7f800001;
    const END_OF_VECTOR: u32 = 0x7f800002;
    const RESERVED_0: u32 = 0x7f800003;
    const RESERVED_4: u32 = 0x7f800007;

    iter::from_fn(move || {
        if src.is_empty() {
            return None;
        }

        let Some((buf, rest)) = src.split_first_chunk::<4>() else {
            src = &[];
            return Some(Err(io::Error::from(io::ErrorKind::InvalidData)));
        };

        let result = match u32::from_le_bytes(*buf) {
            MISSING => Some(Ok(None)),
            END_OF_VECTOR => None,
            RESERVED_0..=RESERVED_4 => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
            n => Some(Ok(Some(f32::from_bits(n)))),
        };

        src = match result {
            Some(Ok(_)) => rest,
            Some(Err(_)) | None => &[],
        };

        result
    })
}
