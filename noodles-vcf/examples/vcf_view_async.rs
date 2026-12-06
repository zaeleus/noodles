//! Validates and prints a VCF file to stdout.
//!
//! The result matches the output of `bcftools view <src>`.

use std::env;

use noodles_vcf as vcf;
use tokio::{
    fs::File,
    io::{self, BufReader, BufWriter},
};

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src)
        .await
        .map(BufReader::new)
        .map(vcf::r#async::io::Reader::new)?;

    let header = reader.read_header().await?;

    let stdout = io::stdout();
    let mut writer = vcf::r#async::io::Writer::new(BufWriter::new(stdout));

    writer.write_header(&header).await?;

    let mut record = vcf::Record::default();

    while reader.read_record(&mut record).await? != 0 {
        writer.write_record(&header, &record).await?;
    }

    Ok(())
}
