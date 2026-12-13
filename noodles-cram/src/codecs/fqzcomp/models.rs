use std::{
    array,
    io::{self, Write},
    num::NonZero,
};

use crate::codecs::range_coder::{Decoder, Encoder, Model};

// § 6.1 "FQZComp Models" (2023-03-15).
const QUALITY_MODEL_COUNT: usize = 1 << 16;

const LENGTH_MODEL_SYMBOL_COUNT: NonZero<usize> = NonZero::new(256).unwrap();
const LENGTH_MODEL_COUNT: usize = 4;

const BOOL_MODEL_SYMBOL_COUNT: NonZero<usize> = NonZero::new(2).unwrap();
const REVERSE_MODEL_SYMBOL_COUNT: NonZero<usize> = BOOL_MODEL_SYMBOL_COUNT;
const DUPLICATE_MODEL_SYMBOL_COUNT: NonZero<usize> = BOOL_MODEL_SYMBOL_COUNT;
const SELECTOR_MODEL_MAX_SYMBOL_COUNT: usize = 256;

pub struct Models {
    pub qual: QualityModels,
    pub len: [Model<{ LENGTH_MODEL_SYMBOL_COUNT.get() }>; LENGTH_MODEL_COUNT],
    pub rev: Model<{ REVERSE_MODEL_SYMBOL_COUNT.get() }>,
    pub dup: Model<{ DUPLICATE_MODEL_SYMBOL_COUNT.get() }>,
    pub sel: Option<Model<SELECTOR_MODEL_MAX_SYMBOL_COUNT>>,
}

impl Models {
    pub fn new(max_symbol_count: NonZero<usize>, selector_count: Option<NonZero<usize>>) -> Models {
        Self {
            qual: QualityModels::new(max_symbol_count),
            len: array::from_fn(|_| Model::new(LENGTH_MODEL_SYMBOL_COUNT)),
            rev: Model::new(REVERSE_MODEL_SYMBOL_COUNT),
            dup: Model::new(DUPLICATE_MODEL_SYMBOL_COUNT),
            sel: selector_count.map(Model::new),
        }
    }
}

pub enum QualityModels {
    N4(Vec<Model<4>>),
    N8(Vec<Model<8>>),
    N16(Vec<Model<16>>),
    N32(Vec<Model<32>>),
    N64(Vec<Model<64>>),
    N128(Vec<Model<128>>),
    N256(Vec<Model<256>>),
}

impl QualityModels {
    fn new(max_symbol_count: NonZero<usize>) -> Self {
        match max_symbol_count.get() {
            1..=4 => Self::N4(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            5..=8 => Self::N8(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            9..=16 => Self::N16(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            17..=32 => Self::N32(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            33..=64 => Self::N64(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            65..=128 => Self::N128(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            129..=256 => Self::N256(vec![Model::new(max_symbol_count); QUALITY_MODEL_COUNT]),
            _ => unreachable!(),
        }
    }

    pub fn decode(&mut self, ctx: u16, src: &mut &[u8], decoder: &mut Decoder) -> io::Result<u8> {
        let i = usize::from(ctx);

        match self {
            QualityModels::N4(models) => models[i].decode(src, decoder),
            QualityModels::N8(models) => models[i].decode(src, decoder),
            QualityModels::N16(models) => models[i].decode(src, decoder),
            QualityModels::N32(models) => models[i].decode(src, decoder),
            QualityModels::N64(models) => models[i].decode(src, decoder),
            QualityModels::N128(models) => models[i].decode(src, decoder),
            QualityModels::N256(models) => models[i].decode(src, decoder),
        }
    }

    pub fn encode<W>(
        &mut self,
        ctx: u16,
        writer: &mut W,
        encoder: &mut Encoder,
        sym: u8,
    ) -> io::Result<()>
    where
        W: Write,
    {
        let i = usize::from(ctx);

        match self {
            QualityModels::N4(models) => models[i].encode(writer, encoder, sym),
            QualityModels::N8(models) => models[i].encode(writer, encoder, sym),
            QualityModels::N16(models) => models[i].encode(writer, encoder, sym),
            QualityModels::N32(models) => models[i].encode(writer, encoder, sym),
            QualityModels::N64(models) => models[i].encode(writer, encoder, sym),
            QualityModels::N128(models) => models[i].encode(writer, encoder, sym),
            QualityModels::N256(models) => models[i].encode(writer, encoder, sym),
        }
    }
}
