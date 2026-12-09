use std::io;

use noodles_vcf::{self as vcf, header::StringMaps, variant::Record};

use super::num::write_u32_le;
use crate::record::codec::encoder::{samples::SampleBufs, site::InfoKeyCache};

/// Appends a record to `dst`, using `info_keys` and `sample_bufs` as scratch.
pub fn write_record<R>(
    dst: &mut Vec<u8>,
    info_keys: &mut InfoKeyCache,
    sample_bufs: &mut SampleBufs,
    header: &vcf::Header,
    string_maps: &StringMaps,
    record: &R,
) -> io::Result<()>
where
    R: Record + ?Sized,
{
    use crate::record::codec::encoder::{samples::write_samples, site::write_site};

    // l_shared and l_indiv are set once the site and samples are written.
    let lengths_start = dst.len();
    dst.extend_from_slice(&[0; 8]);

    let site_start = dst.len();
    write_site(dst, header, string_maps, record, info_keys)?;
    let samples_start = dst.len();

    let samples = record.samples()?;

    if !samples.is_empty() {
        write_samples(dst, sample_bufs, header, string_maps, samples)?;
    };

    let l_shared = u32::try_from(samples_start - site_start)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    let l_indiv = u32::try_from(dst.len() - samples_start)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    let mut lengths = &mut dst[lengths_start..site_start];
    write_u32_le(&mut lengths, l_shared)?;
    write_u32_le(&mut lengths, l_indiv)?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_record() -> Result<(), Box<dyn std::error::Error>> {
        use noodles_core::Position;
        use vcf::header::record::value::{Map, map::Contig};

        let header = vcf::Header::builder()
            .add_contig("sq0", Map::<Contig>::new())
            .build();

        let string_maps = StringMaps::try_from(&header)?;

        let record = vcf::variant::RecordBuf::builder()
            .set_reference_sequence_name("sq0")
            .set_variant_start(Position::MIN)
            .set_reference_bases("A")
            .build();

        let mut buf = Vec::new();
        write_record(
            &mut buf,
            &mut InfoKeyCache::default(),
            &mut SampleBufs::default(),
            &header,
            &string_maps,
            &record,
        )?;

        let expected = [
            0x1c, 0x00, 0x00, 0x00, // l_shared = 28
            0x00, 0x00, 0x00, 0x00, // l_indiv = 0
            0x00, 0x00, 0x00, 0x00, // chrom = 0,
            0x00, 0x00, 0x00, 0x00, // pos = 0 (0-based)
            0x01, 0x00, 0x00, 0x00, // rlen = 1
            0x01, 0x00, 0x80, 0x7f, // qual = Float::Missing
            0x00, 0x00, // n_info = 0
            0x01, 0x00, // n_allele = 1
            0x00, // n_fmt = 0
            0x00, 0x00, 0x00, // n_sample = 0
            0x07, // id = None
            0x17, b'A', // ref = A, alt = []
            0x00, // filter = []
        ];

        assert_eq!(buf, expected);

        Ok(())
    }
}
