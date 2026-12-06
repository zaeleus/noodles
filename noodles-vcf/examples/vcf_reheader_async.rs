//! Replaces the header of a VCF file.
//!
//! This is similar to the functionality of `bcftools reheader --header <header-src> <src>`.
//!
//! Verify the output by piping to `bcftools view --no-version --header`.

use std::env;

use noodles_vcf as vcf;
use tokio::{
    fs::File,
    io::{self, BufReader, BufWriter},
};

fn add_comment(header: &mut vcf::Header) -> Result<(), Box<dyn std::error::Error>> {
    use vcf::header::record::Value;

    header.insert(
        "comment".parse()?,
        Value::from("a comment added by noodles-vcf"),
    )?;

    Ok(())
}

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src)
        .await
        .map(BufReader::new)
        .map(vcf::r#async::io::Reader::new)?;

    let mut header = reader.read_header().await?;
    add_comment(&mut header)?;

    let stdout = io::stdout();
    let mut writer = vcf::r#async::io::Writer::new(BufWriter::new(stdout));

    writer.write_header(&header).await?;

    let mut record = vcf::Record::default();

    while reader.read_record(&mut record).await? != 0 {
        writer.write_record(&header, &record).await?;
    }

    Ok(())
}
