use std::num::NonZero;

use super::ALPHABET_SIZE;

pub const INITIAL_CONTEXT: usize = ALPHABET_SIZE;
pub const CONTINUE_CONTEXT: usize = INITIAL_CONTEXT + 1;

pub const CONTINUE: usize = 3;

pub const MODEL_SYMBOL_COUNT: NonZero<usize> = NonZero::new(4).unwrap();
pub const MODEL_COUNT: usize = CONTINUE_CONTEXT + 1;
