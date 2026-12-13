mod flags;
pub mod parameter;

use std::{io, num::NonZero};

pub use self::{flags::Flags, parameter::Parameter};
use self::{flags::read_flags, parameter::fqz_decode_single_param};
use crate::io::reader::num::read_u8;

// § 6.2 "FQZComp Data Stream" (2023-03-15).
const SELECTOR_TABLE_SIZE: usize = 256;

pub struct Parameters {
    pub gflags: Flags,
    selector_table: Option<Vec<u8>>,
    pub params: Vec<Parameter>,
    pub max_symbol_count: NonZero<usize>,
    pub selector_count: Option<NonZero<usize>>,
}

impl Parameters {
    pub(super) fn selector_table(&self) -> Option<&[u8]> {
        self.selector_table.as_deref()
    }
}

pub fn fqz_decode_params(src: &mut &[u8]) -> io::Result<Parameters> {
    read_version(src)?;

    let flags = read_flags(src)?;

    let mut selector_count = None;

    let parameter_count = if flags.has_parameter_count() {
        let n = read_parameter_count(src)?;
        selector_count = Some(n.checked_add(1).expect("attempt to add with overflow"));
        n
    } else {
        NonZero::<usize>::MIN
    };

    let selector_table = if flags.has_selector_table() {
        selector_count = read_selector_count(src).map(Some)?;
        read_selector_table(src).map(Some)?
    } else {
        None
    };

    let params: Vec<_> = (0..parameter_count.get())
        .map(|_| fqz_decode_single_param(src))
        .collect::<io::Result<_>>()?;

    // SAFETY: `params` is nonempty.
    let max_symbol_count = params
        .iter()
        .map(|param| param.symbol_count())
        .max()
        .unwrap();

    Ok(Parameters {
        gflags: flags,
        selector_table,
        params,
        max_symbol_count,
        selector_count,
    })
}

fn read_version(src: &mut &[u8]) -> io::Result<()> {
    const VERSION: u8 = 5;

    match read_u8(src)? {
        VERSION => Ok(()),
        n => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid version: expected {VERSION}, got {n}"),
        )),
    }
}

fn read_parameter_count(src: &mut &[u8]) -> io::Result<NonZero<usize>> {
    read_u8(src).and_then(|n| {
        NonZero::try_from(usize::from(n)).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

fn read_max_selector(src: &mut &[u8]) -> io::Result<NonZero<u8>> {
    read_u8(src).and_then(|n| {
        NonZero::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

fn read_selector_count(src: &mut &[u8]) -> io::Result<NonZero<usize>> {
    read_max_selector(src).map(|n| {
        NonZero::<usize>::from(n)
            .checked_add(1)
            .expect("attempt to add with overflow")
    })
}

fn read_selector_table(src: &mut &[u8]) -> io::Result<Vec<u8>> {
    read_array(src, SELECTOR_TABLE_SIZE)
}

pub fn read_array(src: &mut &[u8], n: usize) -> io::Result<Vec<u8>> {
    let mut dst = vec![0; n];
    let mut buf = &mut dst[..];

    let mut prev_run_len = 0;
    let mut value: u8 = 0;

    while !buf.is_empty() {
        let run_len = read_u8(src)?;

        let count = if run_len == prev_run_len {
            let m = read_u8(src).map(usize::from)?;
            m + 1
        } else {
            1
        };

        prev_run_len = run_len;

        for _ in 0..count {
            let end = usize::from(run_len);

            let chunk = buf
                .split_off_mut(..end)
                .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidData))?;

            chunk.fill(value);

            if run_len != u8::MAX && !buf.is_empty() {
                value = value
                    .checked_add(1)
                    .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidData))?;
            }
        }
    }

    Ok(dst)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_array() -> io::Result<()> {
        // § 6.2 "FQZComp Data Stream" (2025-04-07)
        assert_eq!(
            read_array(&mut &[1, 1, 0, 0, 1, 1, 2, 4][..], 10)?,
            [0, 1, 3, 4, 5, 6, 7, 7, 7, 7]
        );

        assert_eq!(read_array(&mut &[255, 255, 0, 90][..], 600)?, vec![0; 600]);

        assert_eq!(
            read_array(&mut &[0x01, 0x01, 0xfe][..], 256)?,
            (0..=255).collect::<Vec<_>>()
        );

        // run length > n
        assert!(matches!(
            read_array(&mut &[0x05][..], 4),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // repeated run length > n
        assert!(matches!(
            read_array(&mut &[0x02, 0x02, 0x01][..], 4),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // value > u8::MAX
        assert!(matches!(
            read_array(&mut &[0x01, 0x00, 0x00, 0xfe][..], 256),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        // value > u8::MAX (#504)
        assert!(matches!(
            read_array(&mut &[0x00, 0xff, 0x00][..], 256),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
