use crate::container::block;

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Byte {
    External {
        block_content_id: block::ContentId,
    },
    Huffman {
        alphabet: Vec<i32>,
        bit_lens: Vec<u32>,
    },
}
