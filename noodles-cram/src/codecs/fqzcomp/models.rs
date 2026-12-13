use std::{array, num::NonZero};

use crate::codecs::range_coder::{ArrayModel, Model};

// § 6.1 "FQZComp Models" (2023-03-15).
const QUALITY_MODEL_COUNT: usize = 1 << 16;

const LENGTH_MODEL_SYMBOL_COUNT: NonZero<usize> = NonZero::new(256).unwrap();
const LENGTH_MODEL_COUNT: usize = 4;

const BOOL_MODEL_SYMBOL_COUNT: NonZero<usize> = NonZero::new(2).unwrap();
const REVERSE_MODEL_SYMBOL_COUNT: NonZero<usize> = BOOL_MODEL_SYMBOL_COUNT;
const DUPLICATE_MODEL_SYMBOL_COUNT: NonZero<usize> = BOOL_MODEL_SYMBOL_COUNT;
const SELECTOR_MODEL_MAX_SYMBOL_COUNT: usize = 256;

pub struct Models {
    pub qual: Vec<Model>,
    pub len: [ArrayModel<{ LENGTH_MODEL_SYMBOL_COUNT.get() }>; LENGTH_MODEL_COUNT],
    pub rev: ArrayModel<{ REVERSE_MODEL_SYMBOL_COUNT.get() }>,
    pub dup: ArrayModel<{ DUPLICATE_MODEL_SYMBOL_COUNT.get() }>,
    pub sel: Option<ArrayModel<SELECTOR_MODEL_MAX_SYMBOL_COUNT>>,
}

impl Models {
    pub fn new(max_symbol_count: NonZero<usize>, selector_count: Option<NonZero<usize>>) -> Models {
        Self {
            qual: vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT],
            len: array::from_fn(|_| ArrayModel::new(LENGTH_MODEL_SYMBOL_COUNT)),
            rev: ArrayModel::new(REVERSE_MODEL_SYMBOL_COUNT),
            dup: ArrayModel::new(DUPLICATE_MODEL_SYMBOL_COUNT),
            sel: selector_count.map(ArrayModel::new),
        }
    }
}
