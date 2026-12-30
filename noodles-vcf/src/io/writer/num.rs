use std::io::{self, Write};

use lexical_core::FormattedSize;

pub(crate) fn write_i32<W>(writer: &mut W, n: i32) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; i32::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub(crate) fn write_usize<W>(writer: &mut W, n: usize) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; usize::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub(crate) fn write_f32<W>(writer: &mut W, n: f32) -> io::Result<()>
where
    W: Write,
{
    const FORMAT: u128 = lexical_core::format::STANDARD;

    const OPTIONS: lexical_core::WriteFloatOptions = lexical_core::WriteFloatOptionsBuilder::new()
        .trim_floats(true)
        .build_strict();

    let mut dst = [0; f32::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write_with_options::<_, FORMAT>(n, &mut dst, &OPTIONS);
    writer.write_all(buf)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_i32() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, n: i32, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_i32(buf, n)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, i32::MIN, b"-2147483648")?;
        t(&mut buf, 0, b"0")?;
        t(&mut buf, i32::MAX, b"2147483647")?;

        Ok(())
    }

    #[test]
    fn test_write_usize() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, n: usize, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_usize(buf, n)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, 0, b"0")?;
        t(&mut buf, 8, b"8")?;
        t(&mut buf, 13, b"13")?;

        Ok(())
    }

    #[test]
    fn test_write_f32() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, n: f32, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_f32(buf, n)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, -1.0, b"-1")?;
        t(&mut buf, -0.5, b"-0.5")?;
        t(&mut buf, 0.0, b"0")?;
        t(&mut buf, 0.5, b"0.5")?;
        t(&mut buf, 1.0, b"1")?;
        t(&mut buf, f32::NAN, b"NaN")?;
        t(&mut buf, f32::INFINITY, b"inf")?;
        t(&mut buf, f32::NEG_INFINITY, b"-inf")?;

        Ok(())
    }
}
