//! Adaptive arithmetic coder.

mod decode;
mod encode;
mod flags;
mod rle;

pub use self::flags::Flags;
pub(crate) use self::{decode::decode, encode::encode};
