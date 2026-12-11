use std::{fmt::Debug, io};

use noodles_vcf::{
    self as vcf, header::FileFormat, variant::record::samples::series::value::genotype::Phasing,
};

use crate::record::{
    codec::value::{Int8, Int16, Int32},
    value::array,
};

const VCF_4_4: FileFormat = FileFormat::new(4, 4);

pub(crate) enum Values<'a> {
    Int8(array::Values<'a, i8>),
    Int16(array::Values<'a, i16>),
    Int32(array::Values<'a, i32>),
}

impl Values<'_> {
    fn iter(&self) -> impl Iterator<Item = io::Result<i32>> + '_ {
        let (src, width) = match self {
            Self::Int8(values) => (values.as_ref(), size_of::<i8>()),
            Self::Int16(values) => (values.as_ref(), size_of::<i16>()),
            Self::Int32(values) => (values.as_ref(), size_of::<i32>()),
        };

        src.chunks_exact(width).map_while(|chunk| match *chunk {
            [a] => match Int8::from(a as i8) {
                Int8::Value(n) => Some(Ok(i32::from(n))),
                Int8::EndOfVector => None,
                Int8::Missing | Int8::Reserved(_) => Some(Err(invalid_data())),
            },
            [a, b] => match Int16::from(i16::from_le_bytes([a, b])) {
                Int16::Value(n) => Some(Ok(i32::from(n))),
                Int16::EndOfVector => None,
                Int16::Missing | Int16::Reserved(_) => Some(Err(invalid_data())),
            },
            [a, b, c, d] => match Int32::from(i32::from_le_bytes([a, b, c, d])) {
                Int32::Value(n) => Some(Ok(n)),
                Int32::EndOfVector => None,
                Int32::Missing | Int32::Reserved(_) => Some(Err(invalid_data())),
            },
            _ => Some(Err(invalid_data())),
        })
    }
}

fn invalid_data() -> io::Error {
    io::Error::from(io::ErrorKind::InvalidData)
}

/// A BCF record samples series genotype value.
pub struct Genotype<'a> {
    file_format: FileFormat,
    values: Values<'a>,
}

impl<'a> Genotype<'a> {
    pub(crate) fn new(file_format: FileFormat, values: Values<'a>) -> Self {
        Self {
            file_format,
            values,
        }
    }

    /// Returns an iterator over allele position-phasing pairs.
    pub fn iter(&self) -> impl Iterator<Item = io::Result<(Option<usize>, Phasing)>> + '_ {
        let (first_allele_phasing, error) =
            match first_allele_phasing(self.file_format, &self.values) {
                Ok(phasing) => (phasing, None),
                Err(e) => (Phasing::Unphased, Some(e)),
            };

        // On error, only the error is returned.
        let len = if error.is_some() { 0 } else { usize::MAX };

        error
            .map(Err)
            .into_iter()
            .chain(
                self.values
                    .iter()
                    .take(len)
                    .enumerate()
                    .map(move |(i, result)| {
                        let n = result?;
                        let position = allele_position(n)?;

                        let phasing = if i == 0 {
                            first_allele_phasing
                        } else {
                            allele_phasing(n)
                        };

                        Ok((position, phasing))
                    }),
            )
    }
}

impl Debug for Genotype<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

impl vcf::variant::record::samples::series::value::Genotype for Genotype<'_> {
    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Option<usize>, Phasing)>> + '_> {
        Box::new(self.iter())
    }
}

fn first_allele_phasing(file_format: FileFormat, values: &Values<'_>) -> io::Result<Phasing> {
    // § 6.3.3.9 "Type encoding: Genotype (GT) field" (2024-06-28): "When processing VCF version
    // 4.3 or earlier files, the phasing of the first allele should be treated as missing and
    // inferred from the remaining values."
    if file_format < VCF_4_4 {
        implicit_first_allele_phasing(values)
    } else {
        explicit_first_allele_phasing(values)
    }
}

fn implicit_first_allele_phasing(values: &Values<'_>) -> io::Result<Phasing> {
    for result in values.iter().skip(1) {
        let n = result?;

        if !is_phased(n) {
            return Ok(Phasing::Unphased);
        }
    }

    Ok(Phasing::Phased)
}

fn explicit_first_allele_phasing(values: &Values<'_>) -> io::Result<Phasing> {
    match values.iter().next() {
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
            let values = Values::Int8(array::Values::new(src));
            let genotype = Genotype::new(FileFormat::default(), values);
            assert_eq!(genotype.iter().collect::<io::Result<Vec<_>>>()?, expected);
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

        Ok(())
    }

    #[test]
    fn test_iter_with_wider_integers_and_invalid_values() -> io::Result<()> {
        let expected = [(Some(0), Phasing::Unphased), (Some(299), Phasing::Phased)];

        // 0/299, with an end-of-vector padding value.
        let src: Vec<u8> = [2i16, 601, i16::MIN + 1]
            .into_iter()
            .flat_map(i16::to_le_bytes)
            .collect();
        let genotype = Genotype::new(
            FileFormat::default(),
            Values::Int16(array::Values::new(&src)),
        );
        assert_eq!(genotype.iter().collect::<io::Result<Vec<_>>>()?, expected);

        let src: Vec<u8> = [2i32, 601].into_iter().flat_map(i32::to_le_bytes).collect();
        let genotype = Genotype::new(
            FileFormat::default(),
            Values::Int32(array::Values::new(&src)),
        );
        assert_eq!(genotype.iter().collect::<io::Result<Vec<_>>>()?, expected);

        // A missing value (0x80) is invalid in a genotype.
        let src = [0x02, 0x80];
        let genotype = Genotype::new(
            FileFormat::default(),
            Values::Int8(array::Values::new(&src)),
        );
        assert!(genotype.iter().any(|result| result.is_err()));

        // VCF 4.4 reads the first allele's phasing from the first value, which is absent here: one
        // error, then nothing.
        let src = [0x81];
        let genotype = Genotype::new(
            FileFormat::new(4, 4),
            Values::Int8(array::Values::new(&src)),
        );
        let actual: Vec<_> = genotype.iter().collect();
        assert_eq!(actual.len(), 1);
        assert!(actual[0].is_err());

        Ok(())
    }

    #[test]
    fn test_first_allele_phasing() -> io::Result<()> {
        const VCF_4_3: FileFormat = FileFormat::new(4, 3);

        let src = [0x02, 0x05]; // |0/1
        let values = Values::Int8(array::Values::new(&src));
        assert_eq!(first_allele_phasing(VCF_4_3, &values)?, Phasing::Phased);
        assert_eq!(first_allele_phasing(VCF_4_4, &values)?, Phasing::Unphased);

        let src = [0x03, 0x04]; // /0|1
        let values = Values::Int8(array::Values::new(&src));
        assert_eq!(first_allele_phasing(VCF_4_3, &values)?, Phasing::Unphased);
        assert_eq!(first_allele_phasing(VCF_4_4, &values)?, Phasing::Phased);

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
