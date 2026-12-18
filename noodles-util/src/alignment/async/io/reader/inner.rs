use std::pin::Pin;

use futures::{Stream, StreamExt};
use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_core::Region;
use noodles_cram as cram;
use noodles_sam as sam;
use tokio::io::{self, AsyncRead, AsyncSeek, BufReader};

use crate::alignment::{Index, Record};

pub(super) enum Inner<R>
where
    R: AsyncRead,
{
    Sam(sam::r#async::io::Reader<BufReader<R>>),
    SamGz(sam::r#async::io::Reader<bgzf::r#async::io::Reader<BufReader<R>>>),
    Bam(bam::r#async::io::Reader<bgzf::r#async::io::Reader<BufReader<R>>>),
    BamRaw(bam::r#async::io::Reader<BufReader<R>>),
    Cram(cram::r#async::io::Reader<BufReader<R>>),
}

impl<R> Inner<R>
where
    R: AsyncRead + Unpin,
{
    pub(super) async fn read_header(&mut self) -> io::Result<sam::Header> {
        match self {
            Self::Sam(reader) => reader.read_header().await,
            Self::SamGz(reader) => reader.read_header().await,
            Self::Bam(reader) => reader.read_header().await,
            Self::BamRaw(reader) => reader.read_header().await,
            Self::Cram(reader) => reader.read_header().await,
        }
    }

    pub(super) fn records<'r, 'h: 'r>(
        &'r mut self,
        header: &'h sam::Header,
    ) -> impl Stream<Item = io::Result<Record>> + 'r {
        let records: Pin<Box<dyn Stream<Item = io::Result<_>>>> = match self {
            Self::Sam(reader) => Box::pin(reader.records().map(|result| result.map(Record::Sam))),
            Self::SamGz(reader) => Box::pin(reader.records().map(|result| result.map(Record::Sam))),
            Self::Bam(reader) => Box::pin(reader.records().map(|result| result.map(Record::Bam))),
            Self::BamRaw(reader) => {
                Box::pin(reader.records().map(|result| result.map(Record::Bam)))
            }

            Self::Cram(reader) => Box::pin(
                reader
                    .records(header)
                    .map(|result| result.map(Record::Cram)),
            ),
        };

        records
    }
}

impl<R> Inner<R>
where
    R: AsyncRead + AsyncSeek + Unpin,
{
    pub(super) fn query<'r, 'h: 'r, 'i: 'r>(
        &'r mut self,
        header: &'h sam::Header,
        index: &'i Index,
        region: &Region,
    ) -> io::Result<impl Stream<Item = io::Result<Record>> + 'r> {
        let records: Pin<Box<dyn Stream<Item = io::Result<_>>>> = match (self, index) {
            (Self::SamGz(reader), Index::Sam(idx)) => {
                let query = reader.query(header, idx, region)?;
                Box::pin(query.records().map(|result| result.map(Record::Sam)))
            }
            (Self::Bam(reader), Index::Bam(idx)) => {
                let query = reader.query(header, idx, region)?;
                Box::pin(query.records().map(|result| result.map(Record::Bam)))
            }
            (Self::Cram(reader), Index::Cram(idx)) => {
                let query = reader.query(header, idx, region)?;
                Box::pin(query.records().map(|result| result.map(Record::Cram)))
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "format-index mismatch",
                ));
            }
        };

        Ok(records)
    }

    pub(super) async fn query_unmapped<'r, 'h: 'r, 'i: 'r>(
        &'r mut self,
        header: &'h sam::Header,
        index: &'i Index,
    ) -> io::Result<impl Stream<Item = io::Result<Record>> + 'r> {
        let records: Pin<Box<dyn Stream<Item = io::Result<_>>>> = match (self, index) {
            (Self::SamGz(reader), Index::Sam(idx)) => {
                let query = reader.query_unmapped(idx).await?;
                Box::pin(query.map(|result| result.map(Record::Sam)))
            }
            (Self::Bam(reader), Index::Bam(idx)) => {
                let query = reader.query_unmapped(idx).await?;
                Box::pin(query.map(|result| result.map(Record::Bam)))
            }
            (Self::Cram(reader), Index::Cram(idx)) => {
                let query = reader.query_unmapped(header, idx).await?;
                Box::pin(query.map(|result| result.map(Record::Cram)))
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "format-index mismatch",
                ));
            }
        };

        Ok(records)
    }
}
