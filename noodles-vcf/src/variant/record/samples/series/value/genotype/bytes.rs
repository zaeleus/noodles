use std::{io, iter};

use super::Phasing;
use crate::header::FileFormat;

const VCF_4_4: FileFormat = FileFormat::new(4, 4);

pub(super) fn iter<const N: usize>(
    file_format: FileFormat,
    mut src: &[u8],
) -> impl Iterator<Item = io::Result<(Option<usize>, Phasing)>> {
    let mut first_allele_phasing = Some(first_allele_phasing::<N>(file_format, src));

    iter::from_fn(move || {
        let first_phasing = match first_allele_phasing.take() {
            Some(Ok(phasing)) => Some(phasing),
            Some(Err(e)) => {
                src = &[];
                return Some(Err(e));
            }
            None => None,
        };

        let n = match read_raw_allele::<N>(&mut src)? {
            Ok(n) => n,
            Err(e) => {
                src = &[];
                return Some(Err(e));
            }
        };

        let position = match allele_position(n) {
            Ok(position) => position,
            Err(e) => {
                src = &[];
                return Some(Err(e));
            }
        };

        let phasing = first_phasing.unwrap_or_else(|| allele_phasing(n));

        Some(Ok((position, phasing)))
    })
}

fn read_raw_allele<const N: usize>(src: &mut &[u8]) -> Option<io::Result<i32>> {
    const INT8_END_OF_VECTOR: i8 = i8::MIN + 1;
    const INT8_MIN_VALUE: i8 = i8::MIN + 8;
    const INT16_END_OF_VECTOR: i16 = i16::MIN + 1;
    const INT16_MIN_VALUE: i16 = i16::MIN + 8;
    const INT32_END_OF_VECTOR: i32 = i32::MIN + 1;
    const INT32_MIN_VALUE: i32 = i32::MIN + 8;

    if src.is_empty() {
        return None;
    }

    let Some((buf, rest)) = src.split_first_chunk::<N>() else {
        *src = &[];
        return Some(Err(io::Error::from(io::ErrorKind::InvalidData)));
    };

    let result = match *buf.as_slice() {
        [b0] => match b0 as i8 {
            INT8_END_OF_VECTOR => None,
            n if n < INT8_MIN_VALUE => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
            n => Some(Ok(i32::from(n))),
        },
        [b0, b1] => match i16::from_le_bytes([b0, b1]) {
            INT16_END_OF_VECTOR => None,
            n if n < INT16_MIN_VALUE => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
            n => Some(Ok(i32::from(n))),
        },
        [b0, b1, b2, b3] => match i32::from_le_bytes([b0, b1, b2, b3]) {
            INT32_END_OF_VECTOR => None,
            n if n < INT32_MIN_VALUE => Some(Err(io::Error::from(io::ErrorKind::InvalidData))),
            n => Some(Ok(n)),
        },
        _ => unreachable!(),
    };

    *src = match result {
        Some(Ok(_)) => rest,
        Some(Err(_)) | None => &[],
    };

    result
}

fn first_allele_phasing<const N: usize>(
    file_format: FileFormat,
    src: &[u8],
) -> io::Result<Phasing> {
    // § 6.3.3.9 "Type encoding: Genotype (GT) field" (2024-06-28): "When processing VCF version
    // 4.3 or earlier files, the phasing of the first allele should be treated as missing and
    // inferred from the remaining values."
    if file_format < VCF_4_4 {
        implicit_first_allele_phasing::<N>(src)
    } else {
        explicit_first_allele_phasing::<N>(src)
    }
}

fn implicit_first_allele_phasing<const N: usize>(mut src: &[u8]) -> io::Result<Phasing> {
    if let Some(result) = read_raw_allele::<N>(&mut src) {
        result?;
    }

    while let Some(result) = read_raw_allele::<N>(&mut src) {
        let n = result?;

        if !is_phased(n) {
            return Ok(Phasing::Unphased);
        }
    }

    Ok(Phasing::Phased)
}

fn explicit_first_allele_phasing<const N: usize>(mut src: &[u8]) -> io::Result<Phasing> {
    match read_raw_allele::<N>(&mut src) {
        Some(result) => result.map(allele_phasing),
        None => Err(io::Error::from(io::ErrorKind::InvalidData)),
    }
}

fn allele_phasing(n: i32) -> Phasing {
    if is_phased(n) {
        Phasing::Phased
    } else {
        Phasing::Unphased
    }
}

fn is_phased(n: i32) -> bool {
    n & 0x01 == 1
}

fn allele_position(n: i32) -> io::Result<Option<usize>> {
    const MISSING: i32 = 0;

    if n < 0 {
        return Err(io::Error::from(io::ErrorKind::InvalidData));
    }

    match n >> 1 {
        MISSING => Ok(None),
        m => usize::try_from(m - 1)
            .map(Some)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_iter() -> io::Result<()> {
        fn t(src: &[u8], expected: &[(Option<usize>, Phasing)]) -> io::Result<()> {
            let actual: Vec<_> =
                iter::<1>(FileFormat::default(), src).collect::<io::Result<_>>()?;
            assert_eq!(actual, expected);
            Ok(())
        }

        t(
            &[0x02, 0x02],
            &[(Some(0), Phasing::Unphased), (Some(0), Phasing::Unphased)],
        )?;
        t(
            &[0x02, 0x04],
            &[(Some(0), Phasing::Unphased), (Some(1), Phasing::Unphased)],
        )?;
        t(
            &[0x04, 0x04],
            &[(Some(1), Phasing::Unphased), (Some(1), Phasing::Unphased)],
        )?;
        t(
            &[0x02, 0x05],
            &[(Some(0), Phasing::Unphased), (Some(1), Phasing::Phased)],
        )?;
        t(
            &[0x00, 0x00],
            &[(None, Phasing::Unphased), (None, Phasing::Unphased)],
        )?;
        t(&[0x02], &[(Some(0), Phasing::Unphased)])?;
        t(&[0x04], &[(Some(1), Phasing::Unphased)])?;
        t(
            &[0x02, 0x04, 0x06],
            &[
                (Some(0), Phasing::Unphased),
                (Some(1), Phasing::Unphased),
                (Some(2), Phasing::Unphased),
            ],
        )?;
        t(
            &[0x02, 0x04, 0x07],
            &[
                (Some(0), Phasing::Unphased),
                (Some(1), Phasing::Unphased),
                (Some(2), Phasing::Phased),
            ],
        )?;
        t(&[0x02, 0x81], &[(Some(0), Phasing::Unphased)])?;

        let src = [0x02, 0x00, 0x05, 0x00];
        let actual: Vec<_> = iter::<2>(FileFormat::default(), &src).collect::<io::Result<_>>()?;
        assert_eq!(
            actual,
            &[(Some(0), Phasing::Unphased), (Some(1), Phasing::Phased)],
        );

        let src = [0x02, 0x00, 0x00, 0x00, 0x05, 0x00, 0x00, 0x00];
        let actual: Vec<_> = iter::<4>(FileFormat::default(), &src).collect::<io::Result<_>>()?;
        assert_eq!(
            actual,
            &[(Some(0), Phasing::Unphased), (Some(1), Phasing::Phased)],
        );

        assert!(matches!(
            iter::<2>(FileFormat::default(), &[0x02]).collect::<io::Result<Vec<_>>>(),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_first_allele_phasing() -> io::Result<()> {
        const VCF_4_3: FileFormat = FileFormat::new(4, 3);

        let src = [0x02, 0x05]; // |0/1
        assert_eq!(first_allele_phasing::<1>(VCF_4_3, &src)?, Phasing::Phased);
        assert_eq!(first_allele_phasing::<1>(VCF_4_4, &src)?, Phasing::Unphased);

        let src = [0x03, 0x04]; // /0|1
        assert_eq!(first_allele_phasing::<1>(VCF_4_3, &src)?, Phasing::Unphased);
        assert_eq!(first_allele_phasing::<1>(VCF_4_4, &src)?, Phasing::Phased);

        Ok(())
    }

    #[test]
    fn test_is_phased() {
        assert!(!is_phased(0x00));
        assert!(is_phased(0x01));
    }

    #[test]
    fn test_allele_position() -> io::Result<()> {
        assert!(allele_position(0x00)?.is_none());
        assert!(allele_position(0x01)?.is_none());
        assert_eq!(allele_position(0x02)?, Some(0));
        assert_eq!(allele_position(0x03)?, Some(0));

        assert!(matches!(allele_position(-1), Err(e) if e.kind() == io::ErrorKind::InvalidData));

        Ok(())
    }
}
