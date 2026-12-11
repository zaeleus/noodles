use std::io::{self, Write};

// Two-digit lookup table, as in pasta (https://github.com/DylanCosto/pasta), `number::push_int`.
const DIGITS: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

pub(crate) fn write_i32<W>(writer: &mut W, n: i32) -> io::Result<()>
where
    W: Write,
{
    let mut buf = [0; 11];
    let mut i = format_u64(&mut buf, u64::from(n.unsigned_abs()));

    if n < 0 {
        i -= 1;
        buf[i] = b'-';
    }

    writer.write_all(&buf[i..])
}

pub(crate) fn write_usize<W>(writer: &mut W, n: usize) -> io::Result<()>
where
    W: Write,
{
    let mut buf = [0; 20];
    let i = format_u64(&mut buf, n as u64);
    writer.write_all(&buf[i..])
}

// Writes the digits of `n` at the end of `buf`, two at a time, and returns where they start.
fn format_u64(buf: &mut [u8], mut n: u64) -> usize {
    let mut i = buf.len();

    while n >= 100 {
        let d = (n % 100) as usize * 2;
        n /= 100;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS[d..d + 2]);
    }

    if n >= 10 {
        let d = n as usize * 2;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS[d..d + 2]);
    } else {
        i -= 1;
        buf[i] = b'0' + n as u8;
    }

    i
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_i32() -> io::Result<()> {
        let mut buf = Vec::new();

        for n in [
            0,
            9,
            10,
            99,
            100,
            12345,
            -1,
            -10,
            -100,
            i32::MIN + 8,
            i32::MIN,
            i32::MAX,
        ] {
            buf.clear();
            write_i32(&mut buf, n)?;
            assert_eq!(buf, n.to_string().as_bytes());
        }

        Ok(())
    }

    #[test]
    fn test_write_usize() -> io::Result<()> {
        let mut buf = Vec::new();

        for n in [0, 9, 10, 99, 100, 101, 1000, usize::MAX] {
            buf.clear();
            write_usize(&mut buf, n)?;
            assert_eq!(buf, n.to_string().as_bytes());
        }

        Ok(())
    }
}
