//! Variant record.

mod alternate_bases;
mod filters;
mod ids;
pub mod info;
mod reference_bases;
pub mod samples;

use std::io;

use noodles_core::Position;

pub use self::{
    alternate_bases::AlternateBases, filters::Filters, ids::Ids, info::Info,
    reference_bases::ReferenceBases, samples::Samples,
};
use crate::{Header, header::FileFormat};

/// A variant record.
pub trait Record {
    /// Returns the reference sequence name.
    fn reference_sequence_name<'a, 'h: 'a>(&'a self, header: &'h Header) -> io::Result<&'a str>;

    /// Returns the variant start position.
    ///
    /// This position is 1-based, inclusive.
    fn variant_start(&self) -> Option<io::Result<Position>>;

    /// Returns the IDs.
    fn ids(&self) -> Box<dyn Ids + '_>;

    /// Returns the reference bases.
    fn reference_bases(&self) -> Box<dyn ReferenceBases + '_>;

    /// Returns the alternate bases.
    fn alternate_bases(&self) -> Box<dyn AlternateBases + '_>;

    /// Returns the quality scores.
    fn quality_score(&self) -> Option<io::Result<f32>>;

    /// Returns the filters.
    fn filters(&self) -> Box<dyn Filters + '_>;

    /// Return the info fields.
    fn info(&self) -> Box<dyn Info + '_>;

    /// Returns the samples.
    fn samples(&self) -> io::Result<Box<dyn Samples + '_>>;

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
    /// For VCF >= 4.5, the end position is calculated using the [variant start position] and the
    /// maximum length of one of the following:
    ///
    ///  1. the [number of reference bases],
    ///  2. the absolute value of the `SVLEN` INFO field value for each `CNV`, `DEL`, `DUP`, or
    ///     `INV` symbolic alternate allele (or a subtype), plus one, because the SVLEN interval
    ///     starts at the base immediately after the variant start position,
    ///  3. the maximum `LEN` samples field value, or
    ///  4. position 1.
    ///
    /// This position is 1-based, inclusive.
    ///
    /// [variant start position]: `Self::variant_start`
    /// [number of reference bases]: `ReferenceBases::len`
    fn variant_end(&self, header: &Header) -> io::Result<Position> {
        const VCF_4_5: FileFormat = FileFormat::new(4, 5);

        let reference_bases = self.reference_bases();

        let len = if header.file_format() < VCF_4_5 {
            if let Some(position) = info_end(header, &self.info()).transpose()? {
                return Ok(position);
            } else {
                reference_bases_len(reference_bases.as_ref())?
            }
        } else {
            let mut max_len = reference_bases_len(reference_bases.as_ref())?;

            let alternate_bases = self.alternate_bases();

            if let Some(Some(len)) =
                info_max_sv_len(header, &self.info(), alternate_bases.as_ref()).transpose()?
            {
                max_len = max_len.max(len);
            }

            let samples = self.samples()?;
            if let Some(Some(len)) = samples_max_len(header, &samples).transpose()? {
                max_len = max_len.max(len);
            }

            max_len
        };

        let start = self.variant_start().transpose()?.unwrap_or(Position::MIN);

        start
            .checked_add(len - 1)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "position overflow"))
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

fn info_max_sv_len<I, A>(
    header: &Header,
    info: &I,
    alternate_bases: &A,
) -> Option<io::Result<Option<usize>>>
where
    I: Info,
    A: AlternateBases + ?Sized,
{
    use self::info::field::{Value, key, value::Array};

    let value = match info.get(header, key::SV_LENGTHS).transpose() {
        Ok(value) => value??,
        Err(e) => return Some(Err(e)),
    };

    let mut max_len: Option<usize> = None;

    match value {
        Value::Array(Array::Integer(values)) => {
            for (result, allele) in values.iter().zip(alternate_bases.iter()) {
                let n = match result {
                    Ok(Some(n)) => n,
                    Ok(None) => continue,
                    Err(e) => return Some(Err(e)),
                };

                let allele = match allele {
                    Ok(Some(allele)) => allele,
                    Ok(None) => continue,
                    Err(e) => return Some(Err(e)),
                };

                if is_sv_len_on_ref_allele(allele) {
                    let len = match usize::try_from(n.unsigned_abs()) {
                        Ok(len) => len + 1,
                        Err(_) => {
                            return Some(Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid INFO SVLEN value",
                            )));
                        }
                    };

                    max_len = max_len.map(|m| m.max(len)).or(Some(len));
                }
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

// Returns whether `SVLEN` for the given alternate allele is the length of the interval on the
// reference sequence. A symbolic allele of type `CNV`, `DEL`, `DUP`, or `INV`, or a subtype
// (e.g. `<CNV:TR>`), starts at the base immediately after the variant start position.
fn is_sv_len_on_ref_allele(allele: &str) -> bool {
    const PREFIXES: [&[u8]; 4] = [b"<CNV", b"<DEL", b"<DUP", b"<INV"];

    let bytes = allele.as_bytes();

    bytes.len() >= 5
        && bytes[bytes.len() - 1] == b'>'
        && matches!(bytes[4], b'>' | b':')
        && PREFIXES.iter().any(|prefix| bytes.starts_with(prefix))
}

fn samples_max_len<S>(header: &Header, samples: &S) -> Option<io::Result<Option<usize>>>
where
    S: Samples,
{
    use self::samples::{keys::key, series::Value};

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
        use crate::variant::{
            record::info::field::key,
            record_buf::{AlternateBases, info::field::Value},
        };

        let alternate_bases: AlternateBases = [
            Some(String::from("<DEL>")),
            Some(String::from("<DUP>")),
            Some(String::from("<INV>")),
        ]
        .into_iter()
        .collect();

        let record = RecordBuf::builder()
            .set_reference_bases("ACGT")
            .set_alternate_bases(alternate_bases)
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

        Ok(())
    }

    #[test]
    fn test_variant_end_with_info_sv_len_symbolic_alleles() -> Result<(), Box<dyn std::error::Error>>
    {
        use crate::variant::{record::info::field::key, record_buf::info::field::Value};

        struct Case {
            position: usize,
            reference_bases: &'static str,
            alternate_bases: &'static [&'static str],
            sv_len: Vec<Option<i32>>,
            expected: usize,
        }

        let cases = [
            // Symbolic SVs with SVLEN on the reference start at POS + 1.
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["<DEL>"],
                sv_len: vec![Some(30)],
                expected: 230,
            },
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["<DUP>"],
                sv_len: vec![Some(30)],
                expected: 230,
            },
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["<INV>"],
                sv_len: vec![Some(30)],
                expected: 230,
            },
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["<CNV>"],
                sv_len: vec![Some(30)],
                expected: 230,
            },
            // A negative SVLEN is treated as positive.
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["<DEL>"],
                sv_len: vec![Some(-30)],
                expected: 230,
            },
            // Subtypes use SVLEN as the reference length, too.
            Case {
                position: 160616002,
                reference_bases: "T",
                alternate_bases: &["<CNV:TR>"],
                sv_len: vec![Some(30751)],
                expected: 160646753,
            },
            // Insertions have no reference length.
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["<INS>"],
                sv_len: vec![Some(30)],
                expected: 200,
            },
            // SVLEN values are paired with their corresponding ALT allele.
            Case {
                position: 1000,
                reference_bases: "T",
                alternate_bases: &["<DEL>", "T", "<DUP>"],
                sv_len: vec![Some(21), None, Some(21)],
                expected: 1021,
            },
            // SVLEN is ignored when no ALT allele uses it as a reference length.
            Case {
                position: 200,
                reference_bases: "T",
                alternate_bases: &["T"],
                sv_len: vec![Some(30)],
                expected: 200,
            },
        ];

        let header = Header::builder().set_file_format(VCF_4_5).build();

        for case in cases {
            let alternate_bases = case
                .alternate_bases
                .iter()
                .map(|allele| Some(String::from(*allele)))
                .collect();

            let record = RecordBuf::builder()
                .set_variant_start(Position::try_from(case.position)?)
                .set_reference_bases(case.reference_bases)
                .set_alternate_bases(alternate_bases)
                .set_info(
                    [(
                        String::from(key::SV_LENGTHS),
                        Some(Value::from(case.sv_len)),
                    )]
                    .into_iter()
                    .collect(),
                )
                .build();

            assert_eq!(
                Record::variant_end(&record, &header)?,
                Position::try_from(case.expected)?,
                "position: {}, ALT: {:?}",
                case.position,
                case.alternate_bases
            );
        }

        Ok(())
    }

    #[test]
    fn test_variant_end_with_info_sv_len_from_reader() -> Result<(), Box<dyn std::error::Error>> {
        static DATA: &[u8] = b"\
##fileformat=VCFv4.5
##contig=<ID=1,length=1000000>
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length of structural variant\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t200\t.\tT\t<DEL>\t.\t.\tSVLEN=30
1\t200\t.\tT\t<DEL>\t.\t.\tSVLEN=-30
1\t200\t.\tT\t<INS>\t.\t.\tSVLEN=30
1\t1000\t.\tT\t<DEL>,T,<DUP>\t.\t.\tSVLEN=21,.,21
";

        let mut reader = crate::io::Reader::new(DATA);
        let header = reader.read_header()?;

        let mut ends = Vec::new();

        for result in reader.records() {
            let record = result?;
            ends.push(Record::variant_end(&record, &header)?);
        }

        let expected = [230, 230, 200, 1021]
            .into_iter()
            .map(Position::try_from)
            .collect::<Result<Vec<_>, _>>()?;

        assert_eq!(ends, expected);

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
}
