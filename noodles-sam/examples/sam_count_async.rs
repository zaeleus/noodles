//! Counts the number of records in a SAM file.
//!
//! The result matches the output of `samtools view --count <src>`.

use std::env;

use noodles_sam as sam;
use tokio::{fs::File, io::BufReader};

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src)
        .await
        .map(BufReader::new)
        .map(sam::r#async::io::Reader::new)?;

    let mut record = sam::Record::default();
    let mut n = 0;

    while reader.read_record(&mut record).await? != 0 {
        n += 1;
    }

    println!("{n}");

    Ok(())
}
