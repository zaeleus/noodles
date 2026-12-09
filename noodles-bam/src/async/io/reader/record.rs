use tokio::io::{self, AsyncRead, AsyncReadExt};

use crate::io::reader::record::MIN_BUF_LENGTH;

pub(super) async fn read_record<R>(reader: &mut R, buf: &mut Vec<u8>) -> io::Result<usize>
where
    R: AsyncRead + Unpin,
{
    use crate::io::reader::record::validate;

    let Some(block_size) = read_block_size(reader).await? else {
        return Ok(0);
    };

    if block_size < MIN_BUF_LENGTH {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    if block_size > buf.len() {
        // `block_size` is untrusted, so grow the buffer with the bytes read rather than up front.
        buf.clear();

        let len =
            u64::try_from(block_size).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        reader.take(len).read_to_end(buf).await?;

        if buf.len() < block_size {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
    } else {
        reader.read_exact(&mut buf[..block_size]).await?;
    }

    validate(&buf[..block_size])?;

    Ok(block_size)
}

async fn read_block_size<R>(reader: &mut R) -> io::Result<Option<usize>>
where
    R: AsyncRead + Unpin,
{
    let mut buf = [0; size_of::<u32>()];

    match read_exact_or_eof(reader, &mut buf).await? {
        0 => Ok(None),
        _ => {
            let n = u32::from_le_bytes(buf);

            usize::try_from(n)
                .map(Some)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }
    }
}

async fn read_exact_or_eof<R>(reader: &mut R, mut buf: &mut [u8]) -> io::Result<usize>
where
    R: AsyncRead + Unpin,
{
    let mut bytes_read = 0;

    while !buf.is_empty() {
        match reader.read(buf).await {
            Ok(0) => break,
            Ok(n) => {
                buf = &mut buf[n..];
                bytes_read += n;
            }
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }

    if bytes_read > 0 && !buf.is_empty() {
        Err(io::Error::new(io::ErrorKind::UnexpectedEof, "early eof"))
    } else {
        Ok(bytes_read)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[tokio::test]
    async fn test_read_record_with_zero_block_size() {
        let mut buf = Vec::new();

        assert!(matches!(
            read_record(&mut &[0x00, 0x00, 0x00, 0x00][..], &mut buf).await,
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }

    #[tokio::test]
    async fn test_read_block_size() -> io::Result<()> {
        assert_eq!(
            read_block_size(&mut &[0x08, 0x00, 0x00, 0x00][..]).await?,
            Some(8)
        );

        assert_eq!(
            read_block_size(&mut &[0x00, 0x00, 0x00, 0x00][..]).await?,
            Some(0)
        );

        assert!(read_block_size(&mut &[][..]).await?.is_none());

        assert!(matches!(
            read_block_size(&mut &[0x08][..]).await,
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
