use std::collections::VecDeque;

use futures::{Stream, stream};
use noodles_sam as sam;
use tokio::io::{self, AsyncRead};

use super::Reader;
use crate::io::reader::Container;

struct Context<'r, 'h: 'r, R> {
    reader: &'r mut Reader<R>,
    header: &'h sam::Header,
    container: Container,
    records: VecDeque<sam::alignment::RecordBuf>,
}

impl<R> Context<'_, '_, R>
where
    R: AsyncRead + Unpin,
{
    async fn read_container_records(&mut self) -> io::Result<usize> {
        let container_size = self.reader.read_container(&mut self.container).await?;

        if container_size == 0 {
            return Ok(0);
        }

        let compression_header = self.container.compression_header()?;

        self.records.reserve(self.container.header().record_count());

        for result in self.container.slices() {
            let slice = result?;

            let (core_data_src, external_data_srcs) = slice.decode_blocks()?;

            let records = slice.records(
                self.reader.reference_sequence_repository.clone(),
                self.header,
                &compression_header,
                &core_data_src,
                &external_data_srcs,
            )?;

            for record in &records {
                let record_buf =
                    sam::alignment::RecordBuf::try_from_alignment_record(self.header, &record)?;

                self.records.push_back(record_buf);
            }
        }

        Ok(container_size)
    }
}

pub fn records<'r, 'h: 'r, R>(
    reader: &'r mut Reader<R>,
    header: &'h sam::Header,
) -> impl Stream<Item = io::Result<sam::alignment::RecordBuf>> + 'r
where
    R: AsyncRead + Unpin,
{
    let ctx = Context {
        reader,
        header,
        container: Container::default(),
        records: VecDeque::new(),
    };

    Box::pin(stream::try_unfold(ctx, |mut ctx| async {
        loop {
            if let Some(record) = ctx.records.pop_front() {
                return Ok(Some((record, ctx)));
            }

            if ctx.read_container_records().await? == 0 {
                return Ok(None);
            }
        }
    }))
}
