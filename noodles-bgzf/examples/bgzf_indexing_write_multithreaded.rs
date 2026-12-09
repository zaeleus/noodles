//! Compresses a file as a blocked gzip file (BGZF) and writes an associated GZ index (GZI).
//!
//! The result is similar to the output of `bgzip --threads $(nproc) --stdout <src> --output <dst>
//! <src>.`.

use std::{
    collections::VecDeque,
    env,
    fs::File,
    io::{self, Read, Write},
    num::NonZero,
    path::Path,
    thread,
};

use noodles_bgzf::{self as bgzf, gzi, io::multithreaded_writer::LogicalPosition};

const BUF_SIZE: usize = 128 * 1024;

fn main() -> io::Result<()> {
    let mut args = env::args().skip(1);

    let src = args.next().expect("missing src");
    let dst = args.next().expect("missing dst");
    let worker_count = args
        .next()
        .map(|s| s.parse().expect("invalid worker count"))
        .unwrap_or_else(|| thread::available_parallelism().unwrap_or(NonZero::<usize>::MIN));

    let mut reader = File::open(src)?;

    let mut writer = File::create(&dst).map(|f| {
        bgzf::io::multithreaded_writer::Builder::default()
            .set_worker_count(worker_count)
            .track_positions(true)
            .build_from_writer(f)
    })?;

    let mut buf = vec![0; BUF_SIZE];
    let mut uncompressed_pos = 0;
    let mut positions = VecDeque::new();
    let mut entries = Vec::new();

    loop {
        let n = reader.read(&mut buf)?;

        if n == 0 {
            break;
        }

        let mut src = &buf[..n];

        while !src.is_empty() {
            let pos = writer.logical_position();
            positions.push_back((pos, uncompressed_pos));

            let n = writer.write(src)?;

            uncompressed_pos += n as u64;
            src = &src[n..];

            resolve(&mut writer, &mut positions, &mut entries);
        }
    }

    writer.try_finish()?;

    resolve(&mut writer, &mut positions, &mut entries);

    let gzi_dst = Path::new(&dst).with_added_extension("gzi");
    let index = gzi::Index::from(entries);
    gzi::fs::write(gzi_dst, &index)?;

    Ok(())
}

fn resolve<W>(
    writer: &mut bgzf::io::MultithreadedWriter<W>,
    positions: &mut VecDeque<(LogicalPosition, u64)>,
    entries: &mut Vec<(u64, u64)>,
) where
    W: Write + Send + 'static,
{
    while let Some(&(pos, uncompressed_pos)) = positions.front() {
        let Some(virtual_position) = writer.resolve_virtual_position(pos) else {
            break;
        };

        positions.pop_front();

        if virtual_position.compressed() > 0 && virtual_position.uncompressed() == 0 {
            entries.push((virtual_position.compressed(), uncompressed_pos));
        }
    }
}
