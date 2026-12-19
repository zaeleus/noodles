use std::{io, iter};

use noodles_sam::alignment::record::{QualityScores, quality_scores::Encoding};

use super::num::write_u8;

// § 4.2.3 "SEQ and QUAL encoding" (2023-05-24): "Base qualities are stored as bytes in the range
// [0, 93]..."
const MAX_SCORE: u8 = 93;

pub(super) fn write_quality_scores<S>(
    dst: &mut Vec<u8>,
    base_count: usize,
    quality_scores: S,
) -> io::Result<()>
where
    S: QualityScores,
{
    // § 4.2.3 SEQ and QUAL encoding (2022-08-22)
    const MISSING: u8 = 255;

    if quality_scores.len() == base_count {
        match quality_scores.encoding() {
            Some(Encoding::Raw(s)) => write_raw_quality_scores(dst, s)?,
            Some(Encoding::Offset(s, offset)) => write_offset_quality_scores(dst, s, offset)?,
            None => write_generic_quality_scores(dst, quality_scores)?,
        }
    } else if quality_scores.is_empty() {
        dst.extend(iter::repeat_n(MISSING, base_count));
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "sequence-quality scores length mismatch: expected {}, got {}",
                base_count,
                quality_scores.len()
            ),
        ));
    }

    Ok(())
}

fn write_raw_quality_scores(dst: &mut Vec<u8>, src: &[u8]) -> io::Result<()> {
    if src.iter().fold(true, |acc, &n| acc & is_valid_score(n)) {
        dst.extend(src);
        Ok(())
    } else {
        Err(io::Error::from(io::ErrorKind::InvalidInput))
    }
}

fn write_offset_quality_scores(dst: &mut Vec<u8>, src: &[u8], offset: u8) -> io::Result<()> {
    let max = offset.saturating_add(MAX_SCORE);

    if src
        .iter()
        .fold(true, |acc, n| acc & (offset..=max).contains(n))
    {
        dst.extend(src.iter().map(|&n| n - offset));
        Ok(())
    } else {
        Err(io::Error::from(io::ErrorKind::InvalidInput))
    }
}

fn write_generic_quality_scores<S>(dst: &mut Vec<u8>, quality_scores: S) -> io::Result<()>
where
    S: QualityScores,
{
    for result in quality_scores.iter() {
        let n = result?;

        if is_valid_score(n) {
            write_u8(dst, n);
        } else {
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }
    }

    Ok(())
}

fn is_valid_score(score: u8) -> bool {
    score <= MAX_SCORE
}

#[cfg(test)]
mod tests {
    use noodles_sam::alignment::record_buf::QualityScores as QualityScoresBuf;

    use super::*;

    #[test]
    fn test_write_quality_scores() -> Result<(), Box<dyn std::error::Error>> {
        fn t(
            buf: &mut Vec<u8>,
            base_count: usize,
            quality_scores: &QualityScoresBuf,
            expected: &[u8],
        ) -> io::Result<()> {
            buf.clear();
            write_quality_scores(buf, base_count, quality_scores)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, 0, &QualityScoresBuf::default(), &[])?;
        t(
            &mut buf,
            4,
            &QualityScoresBuf::default(),
            &[0xff, 0xff, 0xff, 0xff],
        )?;

        let quality_scores = [45, 35, 43, 50].into_iter().collect();
        t(&mut buf, 4, &quality_scores, &[0x2d, 0x23, 0x2b, 0x32])?;

        buf.clear();
        let quality_scores = [45, 35, 43, 50].into_iter().collect();
        assert!(matches!(
            write_quality_scores(&mut buf, 3, &quality_scores),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_raw_quality_scores() -> io::Result<()> {
        let mut dst = Vec::new();

        dst.clear();
        let quality_scores = [45, 35, 43, 50];
        write_raw_quality_scores(&mut dst, &quality_scores)?;
        assert_eq!(dst, [45, 35, 43, 50]);

        dst.clear();
        let quality_scores = [255];
        assert!(matches!(
            write_raw_quality_scores(&mut dst, &quality_scores),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_offset_quality_scores() -> io::Result<()> {
        let mut dst = Vec::new();

        dst.clear();
        let (quality_scores, offset) = (b"NDLS", b'!');
        write_offset_quality_scores(&mut dst, quality_scores, offset)?;
        assert_eq!(dst, [45, 35, 43, 50]);

        dst.clear();
        let quality_scores = [255];
        assert!(matches!(
            write_offset_quality_scores(&mut dst, &quality_scores, offset),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_generic_quality_scores() -> io::Result<()> {
        let mut dst = Vec::new();

        dst.clear();
        let quality_scores: QualityScoresBuf = [45, 35, 43, 50].into_iter().collect();
        write_generic_quality_scores(&mut dst, &quality_scores)?;
        assert_eq!(dst, [45, 35, 43, 50]);

        dst.clear();
        let quality_scores: QualityScoresBuf = [255].into_iter().collect();
        assert!(matches!(
            write_generic_quality_scores(&mut dst, &quality_scores),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }
}
