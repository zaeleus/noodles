use std::{collections::VecDeque, io::SeekFrom, slice};

use futures::{Stream, stream};
use noodles_core::region::Interval;
use noodles_sam as sam;
use tokio::io::{self, AsyncRead, AsyncSeek};

use super::Reader;
use crate::{
    crai,
    io::reader::{
        Container,
        query::{index_record_intersects, intersects},
    },
};

/// An async reader over records of an async CRAM reader that intersects the given region.
///
/// This is created by calling [`Reader::query`].
pub struct Query<'r, 'h: 'r, 'i: 'r, R> {
    inner: &'r mut Reader<R>,

    header: &'h sam::Header,

    index: slice::Iter<'i, crai::Record>,

    reference_sequence_id: usize,
    interval: Interval,

    records: VecDeque<sam::alignment::RecordBuf>,
}

impl<'r, 'h: 'r, 'i: 'r, R> Query<'r, 'h, 'i, R>
where
    R: AsyncRead + AsyncSeek + Unpin,
{
    pub(super) fn new(
        inner: &'r mut Reader<R>,
        header: &'h sam::Header,
        index: &'i crai::Index,
        reference_sequence_id: usize,
        interval: Interval,
    ) -> Self {
        Self {
            inner,
            header,
            index: index.iter(),
            reference_sequence_id,
            interval,
            records: VecDeque::new(),
        }
    }

    /// Reads a record.
    pub async fn read_record_buf(
        &mut self,
        record: &mut sam::alignment::RecordBuf,
    ) -> io::Result<usize> {
        loop {
            match self.records.pop_front() {
                Some(r) => {
                    *record = r;
                    return Ok(1);
                }
                None => {
                    if self.read_next_container().await.transpose()?.is_none() {
                        return Ok(0);
                    }
                }
            }
        }
    }

    /// Returns a stream over records.
    pub fn records(self) -> impl Stream<Item = io::Result<sam::alignment::RecordBuf>>
    where
        R: AsyncRead + AsyncSeek + Unpin,
    {
        Box::pin(stream::try_unfold(self, |mut ctx| async {
            let mut record = sam::alignment::RecordBuf::default();

            match ctx.read_record_buf(&mut record).await? {
                0 => Ok(None),
                _ => Ok(Some((record, ctx))),
            }
        }))
    }

    async fn read_next_container(&mut self) -> Option<io::Result<()>> {
        let index_record = self.index.next()?;

        if !index_record_intersects(index_record, self.reference_sequence_id, self.interval) {
            return Some(Ok(()));
        }

        if let Err(e) = self
            .inner
            .seek(SeekFrom::Start(index_record.offset()))
            .await
        {
            return Some(Err(e));
        }

        let mut container = Container::default();

        match self.inner.read_container(&mut container).await {
            Ok(0) => return None,
            Ok(_) => {}
            Err(e) => return Some(Err(e)),
        };

        if let Err(e) = self.read_container_records(&container) {
            self.records.clear();
            return Some(Err(e));
        }

        Some(Ok(()))
    }

    fn read_container_records(&mut self, container: &Container) -> io::Result<()> {
        let compression_header = container.compression_header()?;

        for result in container.slices() {
            let slice = result?;

            let (core_data_src, external_data_srcs) = slice.decode_blocks()?;

            let records = slice.records(
                self.inner.reference_sequence_repository.clone(),
                self.header,
                &compression_header,
                &core_data_src,
                &external_data_srcs,
            )?;

            for record in &records {
                if intersects(&record, self.reference_sequence_id, self.interval) {
                    let record_buf =
                        sam::alignment::RecordBuf::try_from_alignment_record(self.header, &record)?;

                    self.records.push_back(record_buf);
                }
            }
        }

        Ok(())
    }
}
