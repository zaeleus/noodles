//! Counts the number of records in a BCF file.
//!
//! The result matches the output of `bcftools view --no-header <src> | wc -l`.

use std::env;

use noodles_bcf as bcf;
use tokio::{fs::File, io};

#[tokio::main]
async fn main() -> io::Result<()> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src).await.map(bcf::r#async::io::Reader::new)?;
    reader.read_header().await?;

    let mut record = bcf::Record::default();
    let mut n = 0;

    while reader.read_record(&mut record).await? != 0 {
        n += 1;
    }

    println!("{n}");

    Ok(())
}
