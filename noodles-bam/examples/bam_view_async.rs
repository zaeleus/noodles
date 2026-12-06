//! Prints a BAM file in the SAM format.
//!
//! The result matches the output of `samtools view <src>`.

use std::env;

use noodles_bam as bam;
use noodles_sam as sam;
use tokio::{
    fs::File,
    io::{self, AsyncWriteExt, BufWriter},
};

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src).await.map(bam::r#async::io::Reader::new)?;
    let header = reader.read_header().await?;

    let stdout = io::stdout();
    let mut writer = sam::r#async::io::Writer::new(BufWriter::new(stdout));

    let mut record = bam::Record::default();

    while reader.read_record(&mut record).await? != 0 {
        writer.write_alignment_record(&header, &record).await?;
    }

    writer.get_mut().shutdown().await?;

    Ok(())
}
