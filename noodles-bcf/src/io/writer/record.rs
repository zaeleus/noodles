use std::io;

use noodles_vcf::{
    self as vcf,
    header::StringMaps,
    variant::{Record, record::Samples},
};

use crate::record::codec::encoder::{samples, site::write_site};

pub fn encode_record<R>(
    dst: &mut Vec<u8>,
    samples_encoder: &mut samples::Encoder,
    header: &vcf::Header,
    string_maps: &StringMaps,
    record: &R,
) -> io::Result<()>
where
    R: Record + ?Sized,
{
    const HEADER_SIZE: usize = size_of::<u32>() * 2;

    let start = dst.len();
    dst.resize(start + HEADER_SIZE, 0);

    write_site(dst, header, string_maps, record)?;
    let site_end = dst.len();

    let l_shared = u32::try_from(site_end - start - HEADER_SIZE)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    let samples = record.samples()?;

    if !samples.is_empty() {
        samples_encoder.write_samples(dst, header, string_maps, samples)?;
    };

    let l_indiv = u32::try_from(dst.len() - site_end)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    let l_shared_end = start + size_of::<u32>();
    dst[start..l_shared_end].copy_from_slice(&l_shared.to_le_bytes());

    let l_indiv_end = l_shared_end + size_of::<u32>();
    dst[l_shared_end..l_indiv_end].copy_from_slice(&l_indiv.to_le_bytes());

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode_record() -> Result<(), Box<dyn std::error::Error>> {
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
        let mut samples_encoder = samples::Encoder::default();

        encode_record(
            &mut buf,
            &mut samples_encoder,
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
