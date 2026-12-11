mod key;
mod values;

use std::io;

use noodles_vcf::{self as vcf, header::StringMaps, variant::record::Samples};

use self::{
    key::write_key,
    values::{write_genotype_values, write_values},
};

pub fn write_samples<S>(
    writer: &mut Vec<u8>,
    header: &vcf::Header,
    string_maps: &StringMaps,
    samples: S,
) -> io::Result<()>
where
    S: Samples,
{
    use noodles_vcf::variant::record::samples::keys::key;

    let sample_count = header.sample_names().len();

    for result in samples.series() {
        let series = result?;

        let key = series.name(header)?;
        write_key(writer, string_maps.strings(), key)?;

        // Sized up front to the header's sample count, so pushing does not reallocate.
        let mut values = Vec::with_capacity(sample_count);

        for result in series.iter(header) {
            values.push(result?);
        }

        let format = header.formats().get(key).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "missing FORMAT header record")
        })?;

        if key == key::GENOTYPE {
            write_genotype_values(writer, &values)?;
        } else {
            write_values(writer, format, &values)?;
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use noodles_vcf::header::StringMaps;

    use super::*;

    #[test]
    fn test_write_samples() -> Result<(), Box<dyn std::error::Error>> {
        use vcf::{
            header::record::value::Map,
            variant::{record::samples::keys::key, record_buf::samples::sample::Value},
        };

        let header = vcf::Header::builder()
            .add_format(
                key::CONDITIONAL_GENOTYPE_QUALITY,
                Map::from(key::CONDITIONAL_GENOTYPE_QUALITY),
            )
            .add_format(key::READ_DEPTH, Map::from(key::READ_DEPTH))
            .add_sample_name("sample0")
            .add_sample_name("sample1")
            .build();

        let string_maps = StringMaps::try_from(&header)?;

        let genotypes = vcf::variant::record_buf::Samples::new(
            [
                String::from(key::CONDITIONAL_GENOTYPE_QUALITY),
                String::from(key::READ_DEPTH),
            ]
            .into_iter()
            .collect(),
            vec![
                vec![Some(Value::from(13)), Some(Value::from(5))],
                vec![Some(Value::from(8))],
            ],
        );

        let mut buf = Vec::new();
        write_samples(&mut buf, &header, &string_maps, &genotypes)?;

        let expected = [
            0x11, // string string map index type = Some(Type::Int(1))
            0x01, // string string map index = Some(1) (GQ)
            0x11, // GQ value type = Some(Type::Int8(1))
            0x0d, // GQ[0] = Some(13)
            0x08, // GQ[1] = Some(8)
            0x11, // string string map index type = Some(Type::Int(1))
            0x02, // string string map index = Some(2) (DP)
            0x11, // DP value type = Some(Type::Int8(1))
            0x05, // DP[0] = Some(5)
            0x80, // DP[1] = None
        ];

        assert_eq!(buf, expected);

        Ok(())
    }
}
