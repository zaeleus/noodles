use crate::container::block;

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Integer {
    External {
        block_content_id: block::ContentId,
    },
    Golomb {
        offset: i32,
        m: u32,
    },
    Huffman {
        alphabet: Vec<i32>,
        bit_lens: Vec<u32>,
    },
    Beta {
        offset: i32,
        len: u32,
    },
    Subexp {
        offset: i32,
        k: u32,
    },
    GolombRice {
        offset: i32,
        log2_m: u32,
    },
    Gamma {
        offset: i32,
    },
}
