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

    // `TagEncodings` is a `HashMap`; sort its entries so the output does not depend on the hasher
    // seed.
    let mut entries: Vec<_> = tag_encodings.iter().collect();
    entries.sort_unstable_by_key(|(block_content_id, _)| **block_content_id);

    for (&block_content_id, encoding) in entries {
        write_itf8(writer, block_content_id)?;
        write_byte_array_encoding(writer, encoding)?;
    }

    Ok(())
}

pub(super) fn build_tag_encodings(tag_sets: &TagSets) -> TagEncodings {
    const TAB: u8 = b'\t';

    let mut tag_encodings = TagEncodings::new();

    for &key in tag_sets.iter().flatten() {
        let block_content_id = block::ContentId::from(key);

        tag_encodings
            .entry(block_content_id)
            .or_insert_with(|| match key.ty() {
                Type::Character | Type::Int8 | Type::UInt8 => {
                    Encoding::new(ByteArray::ByteArrayLength {
                        len_encoding: Encoding::new(Integer::Huffman {
                            alphabet: vec![1],
                            bit_lens: vec![0],
                        }),
                        value_encoding: Encoding::new(Byte::External { block_content_id }),
                    })
                }
                Type::Int16 | Type::UInt16 => Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::Huffman {
                        alphabet: vec![2],
                        bit_lens: vec![0],
                    }),
                    value_encoding: Encoding::new(Byte::External { block_content_id }),
                }),
                Type::Int32 | Type::UInt32 | Type::Float => {
                    Encoding::new(ByteArray::ByteArrayLength {
                        len_encoding: Encoding::new(Integer::Huffman {
                            alphabet: vec![4],
                            bit_lens: vec![0],
                        }),
                        value_encoding: Encoding::new(Byte::External { block_content_id }),
                    })
                }
                Type::String | Type::Hex => Encoding::new(ByteArray::ByteArrayStop {
                    stop_byte: TAB,
                    block_content_id,
                }),
                Type::Array => Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::External { block_content_id }),
                    value_encoding: Encoding::new(Byte::External { block_content_id }),
                }),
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
            Key::new(Tag::new(b'x', b'e'), Type::Array),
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
                Encoding::new(ByteArray::ByteArrayStop {
                    stop_byte: b'\t',
                    block_content_id: block::ContentId::from(keys[3]),
                }),
            ),
            (
                block::ContentId::from(keys[4]),
                Encoding::new(ByteArray::ByteArrayLength {
                    len_encoding: Encoding::new(Integer::External {
                        block_content_id: block::ContentId::from(keys[4]),
                    }),
                    value_encoding: Encoding::new(Byte::External {
                        block_content_id: block::ContentId::from(keys[4]),
                    }),
                }),
            ),
        ]
        .into_iter()
        .collect();

        assert_eq!(actual, expected);
    }

    #[test]
    fn test_encode_is_independent_of_insertion_order() -> io::Result<()> {
        let keys: Vec<_> = (b'a'..=b'z')
            .map(|c| Key::new(Tag::new(b'x', c), Type::Int8))
            .collect();

        let forward = build_tag_encodings(&vec![keys.clone()]);

        let mut reversed_keys = keys;
        reversed_keys.reverse();
        let reversed = build_tag_encodings(&vec![reversed_keys]);

        assert_eq!(encode(&forward)?, encode(&reversed)?);

        Ok(())
    }
}
