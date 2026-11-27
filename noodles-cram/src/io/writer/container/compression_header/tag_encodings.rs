use std::io::{self, Write};

use noodles_sam::alignment::record::data::field::Type;

use super::write_byte_array_encoding;
use crate::{
    container::{
        block,
        compression_header::{
            Encoding, TagEncodings,
            encoding::codec::{Byte, ByteArray, Integer},
            preservation_map::TagSets,
        },
    },
    io::writer::{collections::write_array, num::write_itf8},
};

pub fn write_tag_encodings<W>(writer: &mut W, tag_encodings: &TagEncodings) -> io::Result<()>
where
    W: Write,
{
    let buf = encode(tag_encodings)?;
    write_array(writer, &buf)
}

fn encode(tag_encodings: &TagEncodings) -> io::Result<Vec<u8>> {
    let mut buf = Vec::new();
    encode_inner(&mut buf, tag_encodings)?;
    Ok(buf)
}

fn encode_inner<W>(writer: &mut W, tag_encodings: &TagEncodings) -> io::Result<()>
where
    W: Write,
{
    let len = i32::try_from(tag_encodings.len())
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    write_itf8(writer, len)?;

    for (&block_content_id, encoding) in tag_encodings.iter() {
        write_itf8(writer, block_content_id)?;
        write_byte_array_encoding(writer, encoding)?;
    }

    Ok(())
}

pub(super) fn build_tag_encodings(tag_sets: &TagSets) -> TagEncodings {
    let mut tag_encodings = TagEncodings::new();

    for &key in tag_sets.iter().flatten() {
        let block_content_id = block::ContentId::from(key);

        tag_encodings.entry(block_content_id).or_insert_with(|| {
            let len_encoding = match key.ty() {
                Type::Character | Type::Int8 | Type::UInt8 => Encoding::new(Integer::Huffman {
                    alphabet: vec![1],
                    bit_lens: vec![0],
                }),
                Type::Int16 | Type::UInt16 => Encoding::new(Integer::Huffman {
                    alphabet: vec![2],
                    bit_lens: vec![0],
                }),
                Type::Int32 | Type::UInt32 | Type::Float => Encoding::new(Integer::Huffman {
                    alphabet: vec![4],
                    bit_lens: vec![0],
                }),
                Type::String | Type::Hex | Type::Array => {
                    Encoding::new(Integer::External { block_content_id })
                }
            };

            let value_encoding = Encoding::new(Byte::External { block_content_id });

            Encoding::new(ByteArray::ByteArrayLength {
                len_encoding,
                value_encoding,
            })
        });
    }

    tag_encodings
}

#[cfg(test)]
mod tests {
    use noodles_sam::alignment::record::data::field::Tag;

    use super::*;
    use crate::container::compression_header::preservation_map::tag_sets::Key;

    #[test]
    fn test_build_tag_encodings() {
        let keys = [
            Key::new(Tag::new(b'x', b'a'), Type::Int8),
            Key::new(Tag::new(b'x', b'b'), Type::Int16),
            Key::new(Tag::new(b'x', b'c'), Type::Int32),
            Key::new(Tag::new(b'x', b'd'), Type::String),
        ];

        let tag_sets = vec![keys.to_vec()];
        let actual = build_tag_encodings(&tag_sets);

        let expected = [
            (
                block::ContentId::from(keys[0]),
                Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::Huffman {
                        alphabet: vec![1],
                        bit_lens: vec![0],
                    }),
                    value_encoding: Encoding::new(Byte::External {
                        block_content_id: block::ContentId::from(keys[0]),
                    }),
                }),
            ),
            (
                block::ContentId::from(keys[1]),
                Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::Huffman {
                        alphabet: vec![2],
                        bit_lens: vec![0],
                    }),
                    value_encoding: Encoding::new(Byte::External {
                        block_content_id: block::ContentId::from(keys[1]),
                    }),
                }),
            ),
            (
                block::ContentId::from(keys[2]),
                Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::Huffman {
                        alphabet: vec![4],
                        bit_lens: vec![0],
                    }),
                    value_encoding: Encoding::new(Byte::External {
                        block_content_id: block::ContentId::from(keys[2]),
                    }),
                }),
            ),
            (
                block::ContentId::from(keys[3]),
                Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::External {
                        block_content_id: block::ContentId::from(keys[3]),
                    }),
                    value_encoding: Encoding::new(Byte::External {
                        block_content_id: block::ContentId::from(keys[3]),
                    }),
                }),
            ),
        ]
        .into_iter()
        .collect();

        assert_eq!(actual, expected);
    }
}
