use std::io::{self, Read};

use noodles_vcf::{self as vcf, variant::RecordBuf};

use super::record::{read_samples_length, read_site_length};

pub(super) fn read_record_buf<R>(
    reader: &mut R,
    header: &vcf::Header,
    buf: &mut Vec<u8>,
    record: &mut RecordBuf,
) -> io::Result<usize>
where
    R: Read,
{
    use crate::record::codec::decoder::{read_samples, read_site};

    let Some(l_shared) = read_site_length(reader)? else {
        return Ok(0);
    };

    let l_indiv = read_samples_length(reader)?;

    let block_size = l_shared
        .checked_add(l_indiv)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "record length overflow"))?;

    if block_size > buf.len() {
        buf.resize(block_size, 0);
    }

    let dst = &mut buf[..block_size];
    reader.read_exact(dst)?;

    let (mut site_src, mut samples_src) = dst.split_at(l_shared);
    let (n_fmt, n_sample) = read_site(&mut site_src, header, record)?;

    *record.samples_mut() = read_samples(&mut samples_src, header, n_sample, n_fmt)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    Ok(block_size)
}
