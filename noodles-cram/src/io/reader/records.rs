use std::{
    collections::VecDeque,
    io::{self, Read},
};

use noodles_sam as sam;

use super::{Container, Reader};

/// An iterator over records of a CRAM reader.
///
/// This is created by calling [`Reader::records`].
pub struct Records<'r, 'h: 'r, R>
where
    R: Read,
{
    reader: &'r mut Reader<R>,
    header: &'h sam::Header,
    container: Container,
    records: VecDeque<sam::alignment::RecordBuf>,
}

impl<'r, 'h: 'r, R> Records<'r, 'h, R>
where
    R: Read,
{
    pub(crate) fn new(reader: &'r mut Reader<R>, header: &'h sam::Header) -> Self {
        Self {
            reader,
            header,
            container: Container::default(),
            records: VecDeque::new(),
        }
    }

    fn read_container_records(&mut self) -> io::Result<usize> {
        let container_size = self.reader.read_container(&mut self.container)?;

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

impl<R> Iterator for Records<'_, '_, R>
where
    R: Read,
{
    type Item = io::Result<sam::alignment::RecordBuf>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(record) = self.records.pop_front() {
                return Some(Ok(record));
            }

            match self.read_container_records() {
                Ok(0) => return None,
                Ok(_) => {}
                Err(e) => return Some(Err(e)),
            }
        }
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.records.len(), None)
    }
}
