mod builder;

use noodles_csi::{self as csi, binning_index::index::reference_sequence::index::BinnedIndex};

pub(crate) use self::builder::Builder;

pub(crate) type Indexer = csi::binning_index::Indexer<BinnedIndex>;
