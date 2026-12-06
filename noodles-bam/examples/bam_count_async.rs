//! Counts the number of records in a BAM file.
//!
//! The result matches the output of `samtools view --count <src>`.

use std::env;

use noodles_bam as bam;
use tokio::fs::File;

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src).await.map(bam::r#async::io::Reader::new)?;
    reader.read_header().await?;

    let mut record = bam::Record::default();
    let mut n = 0;

    while reader.read_record(&mut record).await? != 0 {
        n += 1;
    }

    println!("{n}");

    Ok(())
}
