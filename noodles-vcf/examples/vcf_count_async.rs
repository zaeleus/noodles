//! Counts the number of records in a VCF file.
//!
//! The result matches the output of `bcftools view --no-header <src> | wc -l`.

use std::env;

use noodles_vcf as vcf;
use tokio::{fs::File, io::BufReader};

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src)
        .await
        .map(BufReader::new)
        .map(vcf::r#async::io::Reader::new)?;

    reader.read_header().await?;

    let mut record = vcf::Record::default();
    let mut n = 0;

    while reader.read_record(&mut record).await? != 0 {
        n += 1;
    }

    println!("{n}");

    Ok(())
}
