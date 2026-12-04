//! Queries a FASTA with a given region.
//!
//! The input FASTA must have an index in the same directory. It uses a repository cache that
//! allows for more efficient (repeated) lookups of a sequence.
//!
//! The result is similar to the output of `samtools faidx --length 80 <src> <region>`.

use std::{env, io};

use noodles_core::Region;
use noodles_fasta::{
    self as fasta,
    record::{Definition, Sequence},
    repository::adapters::{Cache, IndexedReader},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);

    let src = args.next().expect("missing src");
    let region: Region = args.next().expect("missing region").parse()?;

    let reader = fasta::io::indexed_reader::Builder::default().build_from_path(src)?;
    let adapter = Cache::new(IndexedReader::new(reader));
    let repository = fasta::Repository::new(adapter);

    let sequence = repository
        .get_interval(region.name(), region.interval())?
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid region"))?;

    let stdout = io::stdout().lock();
    let mut writer = fasta::io::Writer::new(stdout);

    let record = fasta::Record::new(
        Definition::new(region.to_string(), None),
        Sequence::from(sequence.as_ref().to_vec()),
    );

    writer.write_record(&record)?;

    Ok(())
}
