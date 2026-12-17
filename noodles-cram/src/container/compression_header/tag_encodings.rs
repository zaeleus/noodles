use indexmap::IndexMap;

use super::{Encoding, encoding::codec::ByteArray};
use crate::container::block;

pub type TagEncodings = IndexMap<block::ContentId, Encoding<ByteArray>>;
