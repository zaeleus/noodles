mod flags;

use std::{io, num::NonZero};

pub use self::flags::Flags;
use self::flags::read_flags;
use super::read_array;
use crate::io::reader::num::{read_u8, read_u16_le};

// § 6.2 "FQZComp Data Stream" (2023-03-15).
const QUALITY_MAP_SIZE: usize = 256;
const QUALITIES_TABLE_SIZE: usize = 256;
const POSITIONS_TABLE_SIZE: usize = 1024;
const DELTAS_TABLE_SIZE: usize = 256;

const IDENTITY_MAP: [u8; 256] = build_identity_map();

pub struct Parameter {
    pub context: u16,
    flags: Flags,
    symbol_count: NonZero<usize>,
    pub q_mask: u32,
    pub q_shift: u8,
    pub q_loc: u8,
    pub s_loc: u8,
    quality_map: [u8; QUALITY_MAP_SIZE],
    qualities_table: [u8; QUALITIES_TABLE_SIZE],
    positions_table: [u16; POSITIONS_TABLE_SIZE],
    deltas_table: [u16; DELTAS_TABLE_SIZE],
}

impl Parameter {
    pub fn flags(&self) -> Flags {
        self.flags
    }

    pub fn symbol_count(&self) -> NonZero<usize> {
        self.symbol_count
    }

    pub fn quality_map(&self) -> &[u8; QUALITY_MAP_SIZE] {
        &self.quality_map
    }

    pub fn qualities_table(&self) -> &[u8; QUALITIES_TABLE_SIZE] {
        &self.qualities_table
    }

    pub fn positions_table(&self) -> &[u16; POSITIONS_TABLE_SIZE] {
        &self.positions_table
    }

    pub fn deltas_table(&self) -> &[u16; DELTAS_TABLE_SIZE] {
        &self.deltas_table
    }
}

pub fn fqz_decode_single_param(src: &mut &[u8]) -> io::Result<Parameter> {
    let context = read_u16_le(src)?;
    let flags = read_flags(src)?;
    let max_symbol = read_max_symbol(src)?;

    let (q_bits, q_shift) = read_u4x2(src)?;
    let (q_loc, s_loc) = read_u4x2(src)?;
    let (p_loc, d_loc) = read_u4x2(src)?;

    let quality_map = if flags.has_quality_map() {
        read_quality_map(src, max_symbol)?
    } else {
        IDENTITY_MAP
    };

    let qualities_table = if flags.has_qualities_table() {
        read_qualities_table(src)?
    } else {
        IDENTITY_MAP
    };

    let positions_table = if flags.has_positions_table() {
        read_positions_table(src, p_loc)?
    } else {
        [0; POSITIONS_TABLE_SIZE]
    };

    let deltas_table = if flags.has_deltas_table() {
        read_deltas_table(src, d_loc)?
    } else {
        [0; DELTAS_TABLE_SIZE]
    };

    Ok(Parameter {
        context,
        flags,
        symbol_count: max_to_count(max_symbol),
        q_mask: (1 << q_bits) - 1,
        q_shift,
        q_loc,
        s_loc,
        quality_map,
        qualities_table,
        positions_table,
        deltas_table,
    })
}

fn read_u4x2(src: &mut &[u8]) -> io::Result<(u8, u8)> {
    let n = read_u8(src)?;
    Ok((n >> 4, n & 0x0f))
}

fn read_max_symbol(src: &mut &[u8]) -> io::Result<u8> {
    read_u8(src)
}

fn read_quality_map(src: &mut &[u8], max_symbol: u8) -> io::Result<[u8; QUALITY_MAP_SIZE]> {
    let len = usize::from(max_symbol);

    let buf = src
        .split_off(..len)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    let mut map = [0; QUALITY_MAP_SIZE];
    map[..len].copy_from_slice(buf);
    Ok(map)
}

fn read_qualities_table(src: &mut &[u8]) -> io::Result<[u8; QUALITIES_TABLE_SIZE]> {
    let table = read_array(src, QUALITIES_TABLE_SIZE)?;
    // SAFETY: `table.len() == QUALITIES_TABLE_SIZE`.
    Ok(table.try_into().unwrap())
}

fn read_positions_table(src: &mut &[u8], p_loc: u8) -> io::Result<[u16; POSITIONS_TABLE_SIZE]> {
    let buf = read_array(src, POSITIONS_TABLE_SIZE)?;
    let shift = u32::from(p_loc);
    let mut table = [0; POSITIONS_TABLE_SIZE];

    for (d, &s) in table.iter_mut().zip(&buf) {
        *d = u16::from(s).wrapping_shl(shift);
    }

    Ok(table)
}

fn read_deltas_table(src: &mut &[u8], d_loc: u8) -> io::Result<[u16; DELTAS_TABLE_SIZE]> {
    let buf = read_array(src, DELTAS_TABLE_SIZE)?;
    let shift = u32::from(d_loc);
    let mut table = [0; DELTAS_TABLE_SIZE];

    for (d, &s) in table.iter_mut().zip(&buf) {
        *d = u16::from(s).wrapping_shl(shift);
    }

    Ok(table)
}

const fn build_identity_map() -> [u8; QUALITY_MAP_SIZE] {
    let mut map = [0; QUALITY_MAP_SIZE];
    let mut i = 0;

    while i < map.len() {
        map[i] = i as u8;
        i += 1;
    }

    map
}

fn max_to_count(n: u8) -> NonZero<usize> {
    let m = usize::from(n) + 1;
    // SAFETY: `m > 0`.
    NonZero::new(m).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_u4x2() -> io::Result<()> {
        assert_eq!(read_u4x2(&mut &[0x0f][..])?, (0x00, 0x0f));
        Ok(())
    }
}
