//! Queries a VCF file with a given region.
//!
//! The input VCF must have an associated index in the same directory.
//!
//! The result matches the output `bcftools view --no-header <src> <region>`.

use std::{
    env,
    fs::File,
    io::{self, BufWriter},
};

use noodles_bgzf as bgzf;
use noodles_vcf::{self as vcf, variant::io::Write};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);

    let src = args.next().expect("missing src");
    let region = args.next().map(|s| s.parse()).expect("missing region")?;

    let mut reader = File::open(&src)
        .map(bgzf::io::Reader::new)
        .map(vcf::io::Reader::new)?;

    let header = reader.read_header()?;

    let index = vcf::fs::read_associated_index(&src)?;
    let mut query = reader.query(&header, &index, &region)?;

    let stdout = io::stdout().lock();
    let mut writer = vcf::io::Writer::new(BufWriter::new(stdout));

    let mut record = vcf::Record::default();

    while query.read_record(&mut record)? != 0 {
        writer.write_variant_record(&header, &record)?;
    }

    Ok(())
}
