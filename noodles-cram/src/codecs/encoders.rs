use std::{borrow::Cow, io};

use super::{Encoder, aac, bzip2, gzip, lzma, name_tokenizer, rans_4x8, rans_nx16};
use crate::container::block::CompressionMethod;

#[derive(Default)]
pub(crate) struct Encoders {
    gzip: gzip::Encoder,
    rans_4x8: rans_4x8::Encoder,
}

impl Encoders {
    pub(crate) fn encode(
        &mut self,
        encoder: &Encoder,
        src: &[u8],
    ) -> io::Result<(CompressionMethod, Cow<'_, [u8]>)> {
        match encoder {
            Encoder::Gzip(compression_level) => self
                .gzip
                .encode(*compression_level, src)
                .map(|buf| (CompressionMethod::Gzip, Cow::from(buf))),
            Encoder::Bzip2(compression_level) => bzip2::encode(*compression_level, src)
                .map(|buf| (CompressionMethod::Bzip2, Cow::from(buf))),
            Encoder::Lzma(compression_level) => lzma::encode(*compression_level, src)
                .map(|buf| (CompressionMethod::Lzma, Cow::from(buf))),
            Encoder::Rans4x8(order) => self
                .rans_4x8
                .encode(*order, src)
                .map(|buf| (CompressionMethod::Rans4x8, Cow::from(buf))),
            Encoder::RansNx16(flags) => rans_nx16::encode(*flags, src)
                .map(|buf| (CompressionMethod::RansNx16, Cow::from(buf))),
            Encoder::AdaptiveArithmeticCoding(flags) => aac::encode(*flags, src)
                .map(|buf| (CompressionMethod::AdaptiveArithmeticCoding, Cow::from(buf))),
            Encoder::NameTokenizer => name_tokenizer::encode(src)
                .map(|buf| (CompressionMethod::NameTokenizer, Cow::from(buf))),
            Encoder::Fqzcomp => unimplemented!(),
        }
    }
}
