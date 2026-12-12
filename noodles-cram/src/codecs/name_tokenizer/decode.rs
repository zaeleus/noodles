mod header;

use std::{array, io, num::NonZero};

use bstr::ByteSlice;
use lexical_core::FormattedSize;

use self::header::{CompressionMethod, read_header};
use super::{TYPE_COUNT, Type};
use crate::{
    codecs::{aac, rans_nx16},
    io::reader::num::{read_u8, read_u32_le, read_uint7_as},
};

// § 5 "Name tokenisation codec" (2025-04-07): "A maximum of 128 tokens are permitted within any
// single read name."
const MAX_TOKEN_COUNT: usize = 128;

const NUL: u8 = 0x00;

pub fn decode(mut src: &[u8]) -> io::Result<Vec<u8>> {
    let (uncompressed_size, name_count, compression_method) = read_header(&mut src)?;

    let bufs = read_buffers(&mut src, name_count, compression_method)?;
    let (mut meta_reader, mut token_readers) = build_readers(&bufs)?;

    let diff_count = meta_reader.diff_count().min(name_count.get());
    let token_count = diff_count.saturating_mul(token_readers.len().saturating_sub(1));
    let mut tokens = Tokens::with_capacity(name_count.get(), token_count);

    let mut dst = vec![0; uncompressed_size];
    let mut writer = Writer::new(&mut dst);

    for i in 0..name_count.get() {
        decode_name(
            &mut meta_reader,
            &mut token_readers,
            &mut tokens,
            i,
            &mut writer,
        )?;
    }

    if !writer.is_full() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid destination buffer",
        ));
    }

    Ok(dst)
}

#[derive(Clone, Copy, Default)]
struct TokenSpan {
    start: usize,
    len: usize,
}

impl TokenSpan {
    fn get(self, tokens: &[Token], i: usize) -> Option<Token> {
        if i < self.len {
            tokens.get(self.start + i).copied()
        } else {
            None
        }
    }
}

#[derive(Clone, Copy)]
struct Name {
    tokens: TokenSpan,
    dst_start: usize,
    dst_len: usize,
}

struct Tokens {
    tokens: Vec<Token>,
    names: Vec<Name>,
}

impl Tokens {
    fn with_capacity(name_count: usize, token_count: usize) -> Self {
        Self {
            tokens: Vec::with_capacity(token_count),
            names: Vec::with_capacity(name_count),
        }
    }

    fn get_name(&self, i: usize) -> Option<Name> {
        self.names.get(i).copied()
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Token {
    Char(u8),
    String {
        start: usize,
        len: usize,
    },
    Digits {
        value: u32,
        start: usize,
        len: usize,
    },
    PaddedDigits {
        value: u32,
        width: u8,
        start: usize,
        len: usize,
    },
    Nop,
}

struct MetaReader<'a> {
    ty: &'a [u8],
    dup: &'a [u8],
    diff: &'a [u8],
}

impl<'a> MetaReader<'a> {
    fn diff_count(&self) -> usize {
        self.diff.len() / size_of::<u32>()
    }

    fn read_type(&mut self) -> io::Result<Type> {
        read_u8(&mut self.ty).and_then(decode_type)
    }

    fn read_distance(&mut self, ty: Type) -> io::Result<usize> {
        let reader = match ty {
            Type::Dup => &mut self.dup,
            Type::Diff => &mut self.diff,
            _ => return Err(invalid_type(ty)),
        };

        read_u32_le(reader).and_then(|n| {
            usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        })
    }
}

#[derive(Clone, Debug, Default)]
struct TokenReader<'a> {
    ty: &'a [u8],
    string: &'a [u8],
    char: &'a [u8],
    digits0: &'a [u8],
    dzlen: &'a [u8],
    digits: &'a [u8],
    delta: &'a [u8],
    delta0: &'a [u8],
}

impl<'a> TokenReader<'a> {
    fn read_type(&mut self) -> io::Result<Type> {
        read_u8(&mut self.ty).and_then(decode_type)
    }

    fn decode_token(
        &mut self,
        tokens: &[Token],
        prev_span: TokenSpan,
        t: usize,
        writer: &mut Writer<'_>,
    ) -> io::Result<Option<Token>> {
        match self.read_type()? {
            Type::Char => {
                let b = read_char(&mut self.char)?;
                writer.write_u8(b)?;
                Ok(Some(Token::Char(b)))
            }
            Type::String => {
                let s = read_string(&mut self.string)?;
                let start = writer.position();

                writer.write_string(s)?;

                Ok(Some(Token::String {
                    start,
                    len: s.len(),
                }))
            }
            Type::Digits => {
                let n = read_u32_le(&mut self.digits)?;
                let start = writer.position();

                writer.write_digits(n)?;

                Ok(Some(Token::Digits {
                    value: n,
                    start,
                    len: writer.position() - start,
                }))
            }
            Type::Digits0 => {
                let n = read_u32_le(&mut self.digits0)?;
                let width = read_u8(&mut self.dzlen)?;
                let start = writer.position();

                writer.write_padded_digits(n, width)?;

                Ok(Some(Token::PaddedDigits {
                    value: n,
                    width,
                    start,
                    len: writer.position() - start,
                }))
            }
            Type::Delta => {
                let prev_token = prev_span.get(tokens, t);
                let delta = read_u8(&mut self.delta).map(u32::from)?;

                let Some(Token::Digits { value, .. }) = prev_token else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid previous token: {prev_token:?}"),
                    ));
                };

                let n = value.checked_add(delta).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid delta: attempt to add with overflow",
                    )
                })?;

                let start = writer.position();

                writer.write_digits(n)?;

                Ok(Some(Token::Digits {
                    value: n,
                    start,
                    len: writer.position() - start,
                }))
            }
            Type::Delta0 => {
                let prev_token = prev_span.get(tokens, t);
                let delta = read_u8(&mut self.delta0).map(u32::from)?;

                let Some(Token::PaddedDigits { value, width, .. }) = prev_token else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid previous token: {prev_token:?}"),
                    ));
                };

                let n = value.checked_add(delta).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid delta0: attempt to add with overflow",
                    )
                })?;

                let start = writer.position();

                writer.write_padded_digits(n, width)?;

                Ok(Some(Token::PaddedDigits {
                    value: n,
                    width,
                    start,
                    len: writer.position() - start,
                }))
            }
            Type::Match => {
                let prev_token = prev_span.get(tokens, t);

                match prev_token {
                    Some(token @ Token::Char(b)) => {
                        writer.write_u8(b)?;
                        Ok(Some(token))
                    }
                    Some(
                        token @ (Token::String { start, len }
                        | Token::Digits { start, len, .. }
                        | Token::PaddedDigits { start, len, .. }),
                    ) => {
                        writer.copy_within(start, len)?;
                        Ok(Some(token))
                    }
                    Some(Token::Nop) | None => Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid match: invalid previous token: {prev_token:?}"),
                    )),
                }
            }
            Type::Nop => Ok(Some(Token::Nop)),
            Type::End => Ok(None),
            ty => Err(invalid_type(ty)),
        }
    }
}

fn read_string<'a>(src: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let i = src
        .as_bstr()
        .find_byte(NUL)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    let (buf, rest) = src.split_at(i);

    *src = &rest[1..];

    Ok(buf)
}

fn read_char(src: &mut &[u8]) -> io::Result<u8> {
    match read_u8(src)? {
        NUL => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid character token: NUL",
        )),
        b => Ok(b),
    }
}

#[derive(Default)]
enum Buffer {
    #[default]
    Empty,
    Data(Vec<u8>),
    Duplicate(usize, Type),
}

fn read_buffers(
    src: &mut &[u8],
    name_count: NonZero<usize>,
    compression_method: CompressionMethod,
) -> io::Result<Vec<[Buffer; TYPE_COUNT]>> {
    let mut bufs = Vec::new();

    while !src.is_empty() {
        let n = read_u8(src)?;

        let is_new = n & 0x80 != 0;
        let is_dup = n & 0x40 != 0;
        let ty = decode_type(n & 0x3f)?;

        if is_new {
            if bufs.len() >= MAX_TOKEN_COUNT {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid buffer count",
                ));
            }

            let mut buf = array::from_fn(|_| Buffer::default());

            if ty != Type::Type {
                let mut b = vec![u8::from(Type::Match); name_count.get()];
                b[0] = u8::from(ty);
                buf[0] = Buffer::Data(b);
            }

            bufs.push(buf);
        }

        let buf = bufs
            .last()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty buffers"))?;

        if !matches!(buf[usize::from(ty)], Buffer::Empty) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "duplicate buffer",
            ));
        }

        let ty_buf = if is_dup {
            let j = read_u8(src).map(usize::from)?;
            let dup_type = read_u8(src).and_then(decode_type)?;

            let buf = bufs.get(j).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid duplicate buffer position",
                )
            })?;

            match buf[usize::from(dup_type)] {
                Buffer::Empty => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid duplicate buffer: empty source",
                    ));
                }
                Buffer::Data(_) => Buffer::Duplicate(j, dup_type),
                Buffer::Duplicate(k, orig_type) => Buffer::Duplicate(k, orig_type),
            }
        } else {
            let compressed_size = read_uint7_as(src)?;
            let buf = split_off(src, compressed_size)?;

            let uncompressed_data = match compression_method {
                CompressionMethod::RansNx16 => rans_nx16::decode(buf, 0)?,
                CompressionMethod::AdaptiveArithmeticCoder => aac::decode(buf, 0)?,
            };

            Buffer::Data(uncompressed_data)
        };

        let buf = bufs
            .last_mut()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty buffers"))?;

        buf[usize::from(ty)] = ty_buf;
    }

    Ok(bufs)
}

fn decode_type(n: u8) -> io::Result<Type> {
    match n {
        0 => Ok(Type::Type),
        1 => Ok(Type::String),
        2 => Ok(Type::Char),
        3 => Ok(Type::Digits0),
        4 => Ok(Type::DZLen),
        5 => Ok(Type::Dup),
        6 => Ok(Type::Diff),
        7 => Ok(Type::Digits),
        8 => Ok(Type::Delta),
        9 => Ok(Type::Delta0),
        10 => Ok(Type::Match),
        11 => Ok(Type::Nop),
        12 => Ok(Type::End),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid type: expected <= 12, got {n}"),
        )),
    }
}

fn build_readers(
    bufs: &[[Buffer; TYPE_COUNT]],
) -> io::Result<(MetaReader<'_>, Vec<TokenReader<'_>>)> {
    let (meta_bufs, token_bufs) = bufs
        .split_first()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty readers"))?;

    let meta_reader = MetaReader {
        ty: resolve_slice(bufs, &meta_bufs[usize::from(Type::Type)]),
        dup: resolve_slice(bufs, &meta_bufs[usize::from(Type::Dup)]),
        diff: resolve_slice(bufs, &meta_bufs[usize::from(Type::Diff)]),
    };

    let token_readers = token_bufs
        .iter()
        .map(|bs| TokenReader {
            ty: resolve_slice(bufs, &bs[usize::from(Type::Type)]),
            string: resolve_slice(bufs, &bs[usize::from(Type::String)]),
            char: resolve_slice(bufs, &bs[usize::from(Type::Char)]),
            digits0: resolve_slice(bufs, &bs[usize::from(Type::Digits0)]),
            dzlen: resolve_slice(bufs, &bs[usize::from(Type::DZLen)]),
            digits: resolve_slice(bufs, &bs[usize::from(Type::Digits)]),
            delta: resolve_slice(bufs, &bs[usize::from(Type::Delta)]),
            delta0: resolve_slice(bufs, &bs[usize::from(Type::Delta0)]),
        })
        .collect();

    Ok((meta_reader, token_readers))
}

fn resolve_slice<'a>(bufs: &'a [[Buffer; TYPE_COUNT]], buf: &'a Buffer) -> &'a [u8] {
    match buf {
        Buffer::Empty => &[][..],
        Buffer::Data(b) => b.as_slice(),
        Buffer::Duplicate(j, ty) => match &bufs[*j][usize::from(*ty)] {
            Buffer::Data(b) => b.as_slice(),
            _ => unreachable!(),
        },
    }
}

fn decode_name<'a>(
    meta_reader: &mut MetaReader<'a>,
    token_readers: &mut [TokenReader<'a>],
    tokens: &mut Tokens,
    i: usize,
    writer: &mut Writer<'_>,
) -> io::Result<()> {
    let ty = meta_reader.read_type()?;
    let dist = meta_reader.read_distance(ty)?;

    let j = i.checked_sub(dist).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid distance: attempt to subtract with overflow",
        )
    })?;

    if ty == Type::Dup {
        let name = tokens.get_name(j).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid duplicate distance")
        })?;

        writer.copy_within(name.dst_start, name.dst_len)?;

        tokens.names.push(name);

        Ok(())
    } else {
        let prev_span = tokens
            .get_name(j)
            .map(|name| name.tokens)
            .unwrap_or_default();

        let tokens_start = tokens.tokens.len();
        let dst_start = writer.position();

        for (t, reader) in token_readers.iter_mut().enumerate() {
            if let Some(token) = reader.decode_token(&tokens.tokens, prev_span, t, writer)? {
                tokens.tokens.push(token);
            } else {
                writer.write_u8(NUL)?;

                tokens.names.push(Name {
                    tokens: TokenSpan {
                        start: tokens_start,
                        len: tokens.tokens.len() - tokens_start,
                    },
                    dst_start,
                    dst_len: writer.position() - dst_start,
                });

                return Ok(());
            }
        }

        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing end token",
        ))
    }
}

struct Writer<'a> {
    dst: &'a mut [u8],
    pos: usize,
}

impl<'a> Writer<'a> {
    fn new(dst: &'a mut [u8]) -> Self {
        Self { dst, pos: 0 }
    }

    fn position(&self) -> usize {
        self.pos
    }

    fn is_full(&self) -> bool {
        self.pos == self.dst.len()
    }

    fn write_u8(&mut self, n: u8) -> io::Result<()> {
        let d = self.dst.get_mut(self.pos).ok_or_else(write_zero)?;
        *d = n;
        self.pos += 1;
        Ok(())
    }

    fn write_string(&mut self, src: &[u8]) -> io::Result<()> {
        let end = self.pos.checked_add(src.len()).ok_or_else(write_zero)?;
        let dst = self.dst.get_mut(self.pos..end).ok_or_else(write_zero)?;

        dst.copy_from_slice(src);

        self.pos = end;

        Ok(())
    }

    fn write_digits(&mut self, n: u32) -> io::Result<()> {
        let mut unfilled = &mut self.dst[self.pos..];
        let remaining = unfilled.len();
        write_digits(&mut unfilled, n)?;
        self.pos += remaining - unfilled.len();
        Ok(())
    }

    fn write_padded_digits(&mut self, n: u32, width: u8) -> io::Result<()> {
        let mut unfilled = &mut self.dst[self.pos..];
        let remaining = unfilled.len();
        write_padded_digits(&mut unfilled, n, width)?;
        self.pos += remaining - unfilled.len();
        Ok(())
    }

    fn copy_within(&mut self, start: usize, len: usize) -> io::Result<()> {
        let end = self.pos.checked_add(len).ok_or_else(write_zero)?;

        if end > self.dst.len() {
            return Err(write_zero());
        }

        self.dst.copy_within(start..start + len, self.pos);

        self.pos = end;

        Ok(())
    }
}

fn write_string(dst: &mut &mut [u8], src: &[u8]) -> io::Result<()> {
    let buf = dst.split_off_mut(..src.len()).ok_or_else(write_zero)?;
    buf.copy_from_slice(src);
    Ok(())
}

fn write_digits(dst: &mut &mut [u8], n: u32) -> io::Result<()> {
    if dst.len() >= u32::FORMATTED_SIZE_DECIMAL {
        let len = lexical_core::write(n, dst).len();
        dst.split_off_mut(..len).unwrap();
        Ok(())
    } else {
        let mut buf = [0; u32::FORMATTED_SIZE_DECIMAL];
        let s = lexical_core::write(n, &mut buf);
        write_string(dst, s)
    }
}

fn write_padded_digits(dst: &mut &mut [u8], n: u32, width: u8) -> io::Result<()> {
    const ZERO: u8 = b'0';

    let mut buf = [0; u32::FORMATTED_SIZE_DECIMAL];
    let s = lexical_core::write(n, &mut buf);

    let len = s.len().max(usize::from(width));
    let d = dst.split_off_mut(..len).ok_or_else(write_zero)?;

    let pad = len - s.len();

    if pad > 0 {
        d[..pad].fill(ZERO);
    }

    d[pad..].copy_from_slice(s);

    Ok(())
}

fn split_off<'a>(src: &mut &'a [u8], len: usize) -> io::Result<&'a [u8]> {
    src.split_off(..len)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn invalid_type(ty: Type) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("invalid type: {ty:?}"))
}

fn write_zero() -> io::Error {
    io::Error::from(io::ErrorKind::WriteZero)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        let src = [
            0x59, 0x00, 0x00, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x80, 0x05, 0xa0, 0x03, 0x01,
            0x06, 0x00, 0x06, 0x08, 0xa0, 0x0c, 0x02, 0x00, 0x01, 0x02, 0x10, 0x01, 0x81, 0x0d,
            0x20, 0x0b, 0x49, 0x31, 0x37, 0x5f, 0x30, 0x38, 0x37, 0x36, 0x35, 0x3a, 0x00, 0x87,
            0x06, 0x20, 0x04, 0x02, 0x00, 0x00, 0x00, 0x82, 0x03, 0x20, 0x01, 0x3a, 0x80, 0x05,
            0x20, 0x03, 0x07, 0x0a, 0x08, 0x07, 0x06, 0x20, 0x04, 0x7b, 0x00, 0x00, 0x00, 0x08,
            0x03, 0x20, 0x01, 0x01, 0x82, 0x03, 0x20, 0x01, 0x3a, 0x80, 0x05, 0xa0, 0x03, 0x01,
            0x07, 0x00, 0x07, 0x0e, 0x20, 0x0c, 0x65, 0xf0, 0x00, 0x00, 0x64, 0x06, 0x00, 0x00,
            0x2d, 0xb2, 0x00, 0x00, 0x82, 0x03, 0x20, 0x01, 0x3a, 0x80, 0x05, 0xa0, 0x03, 0x01,
            0x03, 0x00, 0x03, 0x0e, 0x20, 0x0c, 0xe3, 0x06, 0x00, 0x00, 0xa3, 0x21, 0x00, 0x00,
            0x21, 0x3f, 0x00, 0x00, 0x04, 0x05, 0x20, 0x03, 0x05, 0x05, 0x05, 0x82, 0x03, 0x20,
            0x01, 0x23, 0x87, 0x06, 0x20, 0x04, 0x09, 0x00, 0x00, 0x00, 0x80, 0x05, 0xa0, 0x03,
            0x01, 0x0c, 0x00,
        ];

        let actual = decode(&src)?;

        let expected = b"\
I17_08765:2:123:61541:01763#9\0\
I17_08765:2:123:1636:08611#9\0\
I17_08765:2:124:45613:16161#9\0\
";

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_decode_with_arithmetic_coder() -> io::Result<()> {
        let src = [
            0x59, 0x00, 0x00, 0x00, 0x03, 0x00, 0x00, 0x00, 0x01, 0x80, 0x05, 0xa0, 0x03, 0x01,
            0x06, 0x00, 0x06, 0x08, 0xe0, 0x0c, 0x02, 0x00, 0x01, 0x02, 0x10, 0x01, 0x81, 0x0d,
            0x20, 0x0b, 0x49, 0x31, 0x37, 0x5f, 0x30, 0x38, 0x37, 0x36, 0x35, 0x3a, 0x00, 0x87,
            0x06, 0x20, 0x04, 0x02, 0x00, 0x00, 0x00, 0x82, 0x03, 0x20, 0x01, 0x3a, 0x80, 0x05,
            0x20, 0x03, 0x07, 0x0a, 0x08, 0x07, 0x06, 0x20, 0x04, 0x7b, 0x00, 0x00, 0x00, 0x08,
            0x03, 0x20, 0x01, 0x01, 0x82, 0x03, 0x20, 0x01, 0x3a, 0x80, 0x05, 0xa0, 0x03, 0x01,
            0x07, 0x00, 0x07, 0x0e, 0x20, 0x0c, 0x65, 0xf0, 0x00, 0x00, 0x64, 0x06, 0x00, 0x00,
            0x2d, 0xb2, 0x00, 0x00, 0x82, 0x03, 0x20, 0x01, 0x3a, 0x80, 0x05, 0xa0, 0x03, 0x01,
            0x03, 0x00, 0x03, 0x0e, 0x20, 0x0c, 0xe3, 0x06, 0x00, 0x00, 0xa3, 0x21, 0x00, 0x00,
            0x21, 0x3f, 0x00, 0x00, 0x04, 0x05, 0x20, 0x03, 0x05, 0x05, 0x05, 0x82, 0x03, 0x20,
            0x01, 0x23, 0x87, 0x06, 0x20, 0x04, 0x09, 0x00, 0x00, 0x00, 0x80, 0x05, 0xa0, 0x03,
            0x01, 0x0c, 0x00,
        ];

        let actual = decode(&src)?;

        let expected = b"\
I17_08765:2:123:61541:01763#9\0\
I17_08765:2:123:1636:08611#9\0\
I17_08765:2:124:45613:16161#9\0\
";

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_decode_with_dzlen() -> io::Result<()> {
        let src = [
            0x0a, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00, 0x00, 0x80, 0x04, 0x20, 0x02, 0x06,
            0x06, 0x06, 0x07, 0xa0, 0x08, 0x02, 0x00, 0x01, 0x01, 0x10, 0x80, 0x04, 0x20, 0x02,
            0x03, 0x03, 0x03, 0x05, 0xa0, 0x08, 0x01, 0x00, 0x00, 0x04, 0x04, 0x20, 0x02, 0x01,
            0x02, 0x82, 0x03, 0x20, 0x01, 0x3a, 0xc0, 0x01, 0x00, 0x43, 0x01, 0x03, 0x44, 0x01,
            0x04, 0x80, 0x04, 0x20, 0x02, 0x0c, 0x0c,
        ];

        let actual = decode(&src)?;

        let expected = b"0:0\x0000:00\x00";
        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_read_char() -> io::Result<()> {
        assert_eq!(read_char(&mut &b"n"[..])?, b'n');

        assert!(matches!(
            read_char(&mut &[0x00][..]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_decode_type() -> io::Result<()> {
        assert_eq!(decode_type(0)?, Type::Type);
        assert_eq!(decode_type(1)?, Type::String);
        assert_eq!(decode_type(2)?, Type::Char);
        assert_eq!(decode_type(3)?, Type::Digits0);
        assert_eq!(decode_type(4)?, Type::DZLen);
        assert_eq!(decode_type(5)?, Type::Dup);
        assert_eq!(decode_type(6)?, Type::Diff);
        assert_eq!(decode_type(7)?, Type::Digits);
        assert_eq!(decode_type(8)?, Type::Delta);
        assert_eq!(decode_type(9)?, Type::Delta0);
        assert_eq!(decode_type(10)?, Type::Match);
        assert_eq!(decode_type(11)?, Type::Nop);
        assert_eq!(decode_type(12)?, Type::End);

        assert!(matches!(
            decode_type(13),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_write_digits() -> io::Result<()> {
        fn t(n: u32, expected: &[u8]) -> io::Result<()> {
            let mut dst = [0; u32::FORMATTED_SIZE_DECIMAL];
            let mut buf = &mut dst[..];
            write_digits(&mut buf, n)?;
            let len = u32::FORMATTED_SIZE_DECIMAL - buf.len();
            assert_eq!(&dst[..len], expected);

            let mut dst = vec![0; expected.len()];
            let mut buf = &mut dst[..];
            write_digits(&mut buf, n)?;
            assert!(buf.is_empty());
            assert_eq!(dst, expected);

            Ok(())
        }

        t(0, b"0")?;
        t(8, b"8")?;
        t(13, b"13")?;
        t(u32::MAX, b"4294967295")?;

        let mut dst = [0; 1];
        assert!(matches!(
            write_digits(&mut &mut dst[..], 13),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        Ok(())
    }

    #[test]
    fn test_write_padded_digits() -> io::Result<()> {
        fn t(n: u32, width: u8, expected: &[u8]) -> io::Result<()> {
            let mut dst = vec![0; expected.len()];
            let mut buf = &mut dst[..];
            write_padded_digits(&mut buf, n, width)?;
            assert!(buf.is_empty());
            assert_eq!(dst, expected);
            Ok(())
        }

        t(0, 0, b"0")?;
        t(0, 3, b"000")?;
        t(8, 3, b"008")?;
        t(10946, 3, b"10946")?;
        t(u32::MAX, 10, b"4294967295")?;

        // failed for padding
        let mut dst = [0; 1];
        assert!(matches!(
            write_padded_digits(&mut &mut dst[..], 8, 3),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        // failed for digits
        let mut dst = [0; 2];
        assert!(matches!(
            write_padded_digits(&mut &mut dst[..], 8, 3),
            Err(e) if e.kind() == io::ErrorKind::WriteZero
        ));

        Ok(())
    }
}
