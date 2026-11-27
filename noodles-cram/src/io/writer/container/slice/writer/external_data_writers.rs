use std::collections::HashMap;

use crate::container::block;

pub type ExternalDataWriters = HashMap<block::ContentId, Vec<u8>>;
