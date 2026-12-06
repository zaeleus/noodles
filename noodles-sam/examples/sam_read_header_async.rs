//! Prints the header of a SAM file.
//!
//! The result is similar to the output of `samtools head <src>`.

use std::env;

use noodles_sam as sam;
use tokio::{
    fs::File,
    io::{self, BufReader, BufWriter},
};

#[tokio::main]
async fn main() -> io::Result<()> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = File::open(src)
        .await
        .map(BufReader::new)
        .map(sam::r#async::io::Reader::new)?;

    let header = reader.read_header().await?;

    let stdout = io::stdout();
    let mut writer = sam::r#async::io::Writer::new(BufWriter::new(stdout));

    writer.write_header(&header).await?;

    Ok(())
}
