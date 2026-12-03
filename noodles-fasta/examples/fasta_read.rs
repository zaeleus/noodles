//! Prints the reference sequence names and lengths of all the records in a FASTA file.

use std::{env, io};

use noodles_fasta::{self as fasta, record::Definition};

fn main() -> io::Result<()> {
    let src = env::args().nth(1).expect("missing src");

    let mut reader = fasta::io::reader::Builder.build_from_path(src)?;

    let mut definition = Definition::default();
    let mut sequence = Vec::new();

    while reader.read_definition(&mut definition)? != 0 {
        sequence.clear();
        reader.read_sequence(&mut sequence)?;

        println!("{}\t{}", definition.name(), sequence.len());
    }

    Ok(())
}
