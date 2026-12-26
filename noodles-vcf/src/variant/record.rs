//! Variant record.

mod alternate_bases;
mod filters;
mod ids;
pub mod info;
mod reference_bases;
pub mod samples;
mod value;

use std::io;

use noodles_core::Position;

pub use self::{
    alternate_bases::AlternateBases, filters::Filters, ids::Ids, info::Info,
    reference_bases::ReferenceBases, samples::Samples,
};
use crate::{Header, header::FileFormat};

/// A variant record.
pub trait Record {
    /// The IDs type.
    type Ids<'a>: Ids
    where
        Self: 'a;

    /// The reference bases type.
    type ReferenceBases<'a>: ReferenceBases
    where
        Self: 'a;

    /// The alternate bases type.
    type AlternateBases<'a>: AlternateBases
    where
        Self: 'a;

    /// The filters type.
    type Filters<'a>: Filters
    where
        Self: 'a;

    /// The info fields type.
    type Info<'a>: Info
    where
        Self: 'a;

    /// The samples type.
    type Samples<'a>: Samples
    where
        Self: 'a;

    /// Returns the reference sequence name.
    fn reference_sequence_name<'a, 'h: 'a>(&'a self, header: &'h Header) -> io::Result<&'a str>;

    /// Returns the variant start position.
    ///
    /// This position is 1-based, inclusive.
    fn variant_start(&self) -> Option<io::Result<Position>>;

    /// Returns the IDs.
    fn ids(&self) -> Self::Ids<'_>;

    /// Returns the reference bases.
    fn reference_bases(&self) -> Self::ReferenceBases<'_>;

    /// Returns the alternate bases.
    fn alternate_bases(&self) -> Self::AlternateBases<'_>;

    /// Returns the quality scores.
    fn quality_score(&self) -> Option<io::Result<f32>>;

    /// Returns the filters.
    fn filters(&self) -> Self::Filters<'_>;

    /// Return the info fields.
    fn info(&self) -> Self::Info<'_>;

    /// Returns the samples.
    fn samples(&self) -> io::Result<Self::Samples<'_>>;

    /// Returns the variant span.
    fn variant_span(&self, header: &Header) -> io::Result<usize> {
        let start = self.variant_start().transpose()?.unwrap_or(Position::MIN);
        let end = self.variant_end(header)?;
        Ok(usize::from(end) - usize::from(start) + 1)
    }

    /// Resolves the variant end position.
    ///
    /// For VCF < 4.5, this returns the value of the `END` INFO field, if available; otherwise, the
    /// [variant start position] and [number of reference bases].
    ///
    /// For VCF >= 4.5, the end position is the maximum of the following calculated from
    /// [variant start position]:
    ///
    ///  1. the last base of the [reference bases] (`POS + len(REF) - 1`),
    ///  2. the end position from the maximum `SVLEN` INFO field value (`POS + |SVLEN|`) for
    ///     structural variants that span the reference (`DEL`, `DUP`, `INV`, and `CNV`), or
    ///  3. the end position from the maximum `LEN` samples field value (`POS + LEN - 1`).
    ///
    /// This position is 1-based, inclusive.
    ///
    /// [variant start position]: `Self::variant_start`
    /// [reference bases]: `Self::reference_bases`
    fn variant_end(&self, header: &Header) -> io::Result<Position> {
        const VCF_4_5: FileFormat = FileFormat::new(4, 5);

        if header.file_format() < VCF_4_5 {
            if let Some(position) = info_end(header, &self.info()).transpose()? {
                return Ok(position);
            }

            let reference_bases = self.reference_bases();
            let len = reference_bases_len(&reference_bases)?;
            let start = self.variant_start().transpose()?.unwrap_or(Position::MIN);
            return resolve_end(start, len);
        }

        let start = self.variant_start().transpose()?.unwrap_or(Position::MIN);
        let reference_bases = self.reference_bases();
        let len = reference_bases_len(&reference_bases)?;
        let mut end = resolve_end(start, len)?;

        if let Some(Some(len)) =
            info_max_sv_len(header, &self.alternate_bases(), &self.info()).transpose()?
        {
            let sv_end = start
                .checked_add(len)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "position overflow"))?;

            end = end.max(sv_end);
        }

        let samples = self.samples()?;

        if let Some(Some(len)) = samples_max_len(header, &samples).transpose()? {
            end = end.max(resolve_end(start, len)?);
        }

        Ok(end)
    }
}

fn reference_bases_len<B>(reference_bases: &B) -> io::Result<usize>
where
    B: ReferenceBases + ?Sized,
{
    if reference_bases.is_empty() {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid reference bases length",
        ))
    } else {
        Ok(reference_bases.len())
    }
}

fn info_end<I>(header: &Header, info: &I) -> Option<io::Result<Position>>
where
    I: Info,
{
    use self::info::field::{Value, key};

    let value = match info.get(header, key::END_POSITION).transpose() {
        Ok(value) => value??,
        Err(e) => return Some(Err(e)),
    };

    match value {
        Value::Integer(n) => Some(
            usize::try_from(n)
                .and_then(Position::try_from)
                .map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid INFO END position")
                }),
        ),
        _ => Some(Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid INFO END position value",
        ))),
    }
}

fn info_max_sv_len<A, I>(
    header: &Header,
    alternate_bases: &A,
    info: &I,
) -> Option<io::Result<Option<usize>>>
where
    A: AlternateBases,
    I: Info,
{
    use self::info::field::{Value, key, value::Array};

    let value = match info.get(header, key::SV_LENGTHS).transpose() {
        Ok(value) => value??,
        Err(e) => return Some(Err(e)),
    };

    let mut max_len: Option<usize> = None;

    match value {
        Value::Array(Array::Integer(values)) => {
            for (alt_result, sv_len_result) in alternate_bases.iter().zip(values.iter()) {
                let alt = match alt_result {
                    Ok(alt) => alt,
                    Err(e) => return Some(Err(e)),
                };

                let sv_len = match sv_len_result {
                    Ok(sv_len) => sv_len,
                    Err(e) => return Some(Err(e)),
                };

                let (Some(alt), Some(n)) = (alt, sv_len) else {
                    continue;
                };

                let Some("DEL" | "DUP" | "INV" | "CNV") = parse_symbolic_allele_type(alt) else {
                    continue;
                };

                // § 3 "INFO keys used for structural variants" (2026-02-25): "For backwards
                // compatibility, the absolute value of SVLEN should be taken and a negative SVLEN
                // should be treated as positive values."
                let len = match usize::try_from(n.unsigned_abs()) {
                    Ok(len) => len,
                    Err(_) => {
                        return Some(Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid INFO SVLEN value",
                        )));
                    }
                };

                max_len = max_len.map(|n| n.max(len)).or(Some(len));
            }
        }
        _ => {
            return Some(Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid INFO SVLEN position value",
            )));
        }
    }

    Some(Ok(max_len))
}

fn parse_symbolic_allele_type(s: &str) -> Option<&str> {
    const PREFIX: char = '<';
    const SUFFIX: char = '>';
    const SEPARATOR: char = ':';

    let id = s
        .strip_prefix(PREFIX)
        .and_then(|t| t.strip_suffix(SUFFIX))?;
    let ty = id.split_once(SEPARATOR).map_or(id, |(ty, _)| ty);

    if ty.is_empty() { None } else { Some(ty) }
}

fn samples_max_len<S>(header: &Header, samples: &S) -> Option<io::Result<Option<usize>>>
where
    S: Samples,
{
    use self::samples::{Series, keys::key, series::Value};

    let series = match samples.select(header, key::LENGTH)? {
        Ok(series) => series,
        Err(e) => return Some(Err(e)),
    };

    let mut max_len: Option<usize> = None;

    for result in series.iter(header) {
        let value = match result {
            Ok(value) => value,
            Err(e) => return Some(Err(e)),
        };

        match value {
            Some(Value::Integer(n)) => {
                let len = match usize::try_from(n) {
                    Ok(len) => len,
                    Err(_) => {
                        return Some(Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid FORMAT LEN value",
                        )));
                    }
                };

                max_len = max_len.map(|n| n.max(len)).or(Some(len));
            }
            Some(_) => {
                return Some(Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid FORMAT LEN type",
                )));
            }
            None => {}
        }
    }

    Some(Ok(max_len))
}

fn resolve_end(start: Position, len: usize) -> io::Result<Position> {
    start
        .checked_add(len.saturating_sub(1))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "position overflow"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::RecordBuf;

    const VCF_4_2: FileFormat = FileFormat::new(4, 2);
    const VCF_4_5: FileFormat = FileFormat::new(4, 5);

    #[test]
    fn test_variant_span() -> io::Result<()> {
        use crate::variant::{record::info::field::key, record_buf::info::field::Value};

        let record = RecordBuf::builder()
            .set_reference_bases("ACGT")
            .set_info(
                [(String::from(key::END_POSITION), Some(Value::from(8)))]
                    .into_iter()
                    .collect(),
            )
            .build();

        assert_eq!(
            record.variant_span(&Header::builder().set_file_format(VCF_4_2).build())?,
            8
        );

        assert_eq!(
            record.variant_span(&Header::builder().set_file_format(VCF_4_5).build())?,
            4
        );

        let record = RecordBuf::builder().set_reference_bases("ACGT").build();

        assert_eq!(
            record.variant_span(&Header::builder().set_file_format(VCF_4_2).build())?,
            4
        );

        assert_eq!(
            record.variant_span(&Header::builder().set_file_format(VCF_4_5).build())?,
            4
        );

        Ok(())
    }

    #[test]
    fn test_variant_end() -> Result<(), Box<dyn std::error::Error>> {
        use crate::variant::{record::info::field::key, record_buf::info::field::Value};

        let record = RecordBuf::builder()
            .set_reference_bases("ACGT")
            .set_info(
                [(String::from(key::END_POSITION), Some(Value::from(8)))]
                    .into_iter()
                    .collect(),
            )
            .build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_2).build())?,
            Position::try_from(8)?
        );

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(4)?
        );

        let record = RecordBuf::builder().set_reference_bases("ACGT").build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_2).build())?,
            Position::try_from(4)?
        );

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(4)?
        );

        Ok(())
    }

    #[test]
    fn test_variant_end_with_info_sv_len() -> Result<(), Box<dyn std::error::Error>> {
        use crate::variant::{record::info::field::key, record_buf::info::field::Value};

        let record = RecordBuf::builder()
            .set_reference_bases("ACGT")
            .set_alternate_bases(
                [
                    Some(String::from("C")),
                    Some(String::from("<DEL>")),
                    Some(String::from("<CNV:TR>")),
                ]
                .into_iter()
                .collect(),
            )
            .set_info(
                [(
                    String::from(key::SV_LENGTHS),
                    Some(Value::from(vec![None, Some(5), Some(8)])),
                )]
                .into_iter()
                .collect(),
            )
            .build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_2).build())?,
            Position::try_from(4)?
        );

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(9)?
        );

        // § 5.3 "Encoding Structural Variants" (2026-02-25)
        let record = RecordBuf::builder()
            .set_variant_start(Position::try_from(2)?)
            .set_reference_bases("T")
            .set_alternate_bases([Some(String::from("<DEL>"))].into_iter().collect())
            .set_info(
                [(
                    String::from(key::SV_LENGTHS),
                    Some(Value::from(vec![Some(2)])),
                )]
                .into_iter()
                .collect(),
            )
            .build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(4)?
        );

        // § 5.3 "Encoding Structural Variants" (2026-02-25)
        let record = RecordBuf::builder()
            .set_variant_start(Position::try_from(14)?)
            .set_reference_bases("T")
            .set_alternate_bases([Some(String::from("<INS>"))].into_iter().collect())
            .set_info(
                [(
                    String::from(key::SV_LENGTHS),
                    Some(Value::from(vec![Some(100)])),
                )]
                .into_iter()
                .collect(),
            )
            .build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(14)?
        );

        // negative SVLEN
        let record = RecordBuf::builder()
            .set_variant_start(Position::try_from(2)?)
            .set_reference_bases("T")
            .set_alternate_bases([Some(String::from("<DEL>"))].into_iter().collect())
            .set_info(
                [(
                    String::from(key::SV_LENGTHS),
                    Some(Value::from(vec![Some(-2)])),
                )]
                .into_iter()
                .collect(),
            )
            .build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(4)?
        );

        Ok(())
    }

    #[test]
    fn test_variant_end_with_samples_len() -> Result<(), Box<dyn std::error::Error>> {
        use crate::variant::{
            record::samples::keys::key,
            record_buf::{Samples, samples::sample::Value},
        };

        let keys = [String::from(key::LENGTH)].into_iter().collect();
        let values = vec![vec![Some(Value::from(8))]];

        let record = RecordBuf::builder()
            .set_reference_bases("ACGT")
            .set_samples(Samples::new(keys, values))
            .build();

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_2).build())?,
            Position::try_from(4)?
        );

        assert_eq!(
            Record::variant_end(&record, &Header::builder().set_file_format(VCF_4_5).build())?,
            Position::try_from(8)?
        );

        Ok(())
    }

    #[test]
    fn test_parse_symbolic_allele_type() {
        assert_eq!(parse_symbolic_allele_type("<DEL>"), Some("DEL"));
        assert_eq!(parse_symbolic_allele_type("<DEL:ME>"), Some("DEL"));
        assert_eq!(parse_symbolic_allele_type("<*>"), Some("*"));

        assert!(parse_symbolic_allele_type("").is_none());
        assert!(parse_symbolic_allele_type("<>").is_none());
        assert!(parse_symbolic_allele_type("<:ME>").is_none());
        assert!(parse_symbolic_allele_type("C").is_none());
        assert!(parse_symbolic_allele_type("C[1:1[").is_none());
    }
}
