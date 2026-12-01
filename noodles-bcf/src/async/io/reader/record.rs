use tokio::io::{self, AsyncRead, AsyncReadExt};

use crate::{Record, io::reader::record::MIN_SITE_LENGTH};

pub(super) async fn read_record<R>(
    reader: &mut R,
    buf: &mut Vec<u8>,
    record: &mut Record,
) -> io::Result<usize>
where
    R: AsyncRead + Unpin,
{
    let Some(l_shared) = read_site_length(reader).await? else {
        return Ok(0);
    };

    if l_shared < MIN_SITE_LENGTH {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    let l_indiv = read_samples_length(reader).await?;

    let block_size = l_shared
        .checked_add(l_indiv)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "record length overflow"))?;

    if block_size > buf.len() {
        buf.resize(block_size, 0);
    }

    let dst = &mut buf[..block_size];
    reader.read_exact(dst).await?;

    record
        .fields_mut()
        .try_swap_buf(buf, l_shared, block_size)?;

    Ok(block_size)
}

async fn read_site_length<R>(reader: &mut R) -> io::Result<Option<usize>>
where
    R: AsyncRead + Unpin,
{
    let mut buf = [0; size_of::<u32>()];

    match read_exact_or_eof(reader, &mut buf).await? {
        0 => Ok(None),
        _ => {
            let n = u32::from_le_bytes(buf);

            usize::try_from(n)
                .map(Some)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }
}

async fn read_exact_or_eof<R>(reader: &mut R, mut buf: &mut [u8]) -> io::Result<usize>
where
    R: AsyncRead + Unpin,
{
    let mut bytes_read = 0;

    while !buf.is_empty() {
        match reader.read(buf).await {
            Ok(0) => break,
            Ok(n) => {
                buf = &mut buf[n..];
                bytes_read += n;
            }
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }

    if bytes_read > 0 && !buf.is_empty() {
        Err(io::Error::new(io::ErrorKind::UnexpectedEof, "early eof"))
    } else {
        Ok(bytes_read)
    }
}

async fn read_samples_length<R>(reader: &mut R) -> io::Result<usize>
where
    R: AsyncRead + Unpin,
{
    reader
        .read_u32_le()
        .await
        .and_then(|n| usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)))
}

#[cfg(test)]
mod tests {
    use noodles_core::Position;
    use noodles_vcf::{
        self as vcf,
        variant::{
            record::{
                AlternateBases, Filters, Info, Samples, info,
                samples::{self, Sample, series::value::genotype::Phasing},
            },
            record_buf::{
                Samples as VcfGenotypes,
                info::field::Value as InfoFieldValue,
                samples::sample::{Value as GenotypeFieldValue, value::genotype::Allele},
            },
        },
    };

    use super::*;

    #[tokio::test]
    async fn test_read_record() -> Result<(), Box<dyn std::error::Error>> {
        use crate::io::reader::record::tests::{DATA, RAW_HEADER};

        let mut header: vcf::Header = RAW_HEADER.parse()?;
        *header.string_maps_mut() = RAW_HEADER.parse()?;

        let mut reader = &DATA[..];
        let mut buf = Vec::new();
        let mut record = Record::default();
        read_record(&mut reader, &mut buf, &mut record).await?;

        assert_eq!(record.reference_sequence_id()?, 1);
        assert_eq!(
            record.variant_start().transpose()?,
            Some(Position::try_from(101)?)
        );
        assert_eq!(record.rlen()?, 1);
        assert_eq!(record.quality_score()?, Some(30.1));
        assert_eq!(record.ids().as_ref(), b"rs123");
        assert_eq!(record.reference_bases().as_ref(), b"A");
        assert_eq!(
            record
                .alternate_bases()
                .iter()
                .collect::<io::Result<Vec<_>>>()?,
            [Some("C")]
        );

        assert_eq!(
            record
                .filters()
                .iter(&header)
                .collect::<io::Result<Vec<_>>>()?,
            ["PASS"],
        );

        // info

        let actual: vcf::variant::record_buf::Info = record
            .info()
            .iter(&header)
            .map(|result| {
                result.and_then(|(key, value)| {
                    let v = value.map(|v| v.try_into()).transpose()?;
                    Ok((key.into(), v))
                })
            })
            .collect::<io::Result<_>>()?;

        let expected = [
            (String::from("HM3"), Some(InfoFieldValue::Flag)),
            (
                String::from(info::field::key::ALLELE_COUNT),
                Some(InfoFieldValue::from(vec![Some(3)])),
            ),
            (
                String::from(info::field::key::TOTAL_ALLELE_COUNT),
                Some(InfoFieldValue::from(6)),
            ),
            (
                String::from(info::field::key::ANCESTRAL_ALLELE),
                Some(InfoFieldValue::from("C")),
            ),
        ]
        .into_iter()
        .collect();

        assert_eq!(actual, expected);

        // genotypes

        let samples = record.samples()?;

        let keys = samples
            .column_names(&header)
            .map(|result| result.map(String::from))
            .collect::<io::Result<_>>()?;

        let values = samples
            .iter()
            .map(|sample| {
                sample
                    .iter(&header)
                    .map(|result| {
                        result.and_then(|(_, value)| value.map(|v| v.try_into()).transpose())
                    })
                    .collect()
            })
            .collect::<io::Result<_>>()?;

        let actual = VcfGenotypes::new(keys, values);

        let expected = VcfGenotypes::new(
            [
                String::from(samples::keys::key::GENOTYPE),
                String::from(samples::keys::key::CONDITIONAL_GENOTYPE_QUALITY),
                String::from(samples::keys::key::READ_DEPTH),
                String::from(samples::keys::key::READ_DEPTHS),
                String::from(samples::keys::key::ROUNDED_GENOTYPE_LIKELIHOODS),
            ]
            .into_iter()
            .collect(),
            vec![
                vec![
                    Some(GenotypeFieldValue::Genotype(
                        [
                            Allele::new(Some(0), Phasing::Unphased),
                            Allele::new(Some(0), Phasing::Unphased),
                        ]
                        .into_iter()
                        .collect(),
                    )),
                    Some(GenotypeFieldValue::from(10)),
                    Some(GenotypeFieldValue::from(32)),
                    Some(GenotypeFieldValue::from(vec![Some(32), Some(0)])),
                    Some(GenotypeFieldValue::from(vec![Some(0), Some(10), Some(100)])),
                ],
                vec![
                    Some(GenotypeFieldValue::Genotype(
                        [
                            Allele::new(Some(0), Phasing::Unphased),
                            Allele::new(Some(1), Phasing::Unphased),
                        ]
                        .into_iter()
                        .collect(),
                    )),
                    Some(GenotypeFieldValue::from(10)),
                    Some(GenotypeFieldValue::from(48)),
                    Some(GenotypeFieldValue::from(vec![Some(32), Some(16)])),
                    Some(GenotypeFieldValue::from(vec![Some(10), Some(0), Some(100)])),
                ],
                vec![
                    Some(GenotypeFieldValue::Genotype(
                        [
                            Allele::new(Some(1), Phasing::Unphased),
                            Allele::new(Some(1), Phasing::Unphased),
                        ]
                        .into_iter()
                        .collect(),
                    )),
                    Some(GenotypeFieldValue::from(10)),
                    Some(GenotypeFieldValue::from(64)),
                    Some(GenotypeFieldValue::from(vec![Some(0), Some(64)])),
                    Some(GenotypeFieldValue::from(vec![Some(100), Some(10), Some(0)])),
                ],
            ],
        );

        assert_eq!(actual, expected);

        Ok(())
    }

    #[tokio::test]
    async fn test_read_record_at_eof() -> io::Result<()> {
        let mut buf = Vec::new();
        let mut record = Record::default();
        assert_eq!(read_record(&mut &[][..], &mut buf, &mut record).await?, 0);
        Ok(())
    }

    #[tokio::test]
    async fn test_read_record_with_zero_site_length() {
        let src = [
            0x00, 0x00, 0x00, 0x00, // l_shared = 0
            0x00, 0x00, 0x00, 0x00, // l_indiv = 0
        ];

        let mut buf = Vec::new();
        let mut record = Record::default();

        assert!(matches!(
            read_record(&mut &src[..], &mut buf, &mut record).await,
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }

    #[tokio::test]
    async fn test_read_site_length() -> io::Result<()> {
        assert_eq!(
            read_site_length(&mut &[0x08, 0x00, 0x00, 0x00][..]).await?,
            Some(8)
        );

        assert_eq!(
            read_site_length(&mut &[0x00, 0x00, 0x00, 0x00][..]).await?,
            Some(0)
        );

        assert!(read_site_length(&mut &[][..]).await?.is_none());

        assert!(matches!(
            read_site_length(&mut &[0x08][..]).await,
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
