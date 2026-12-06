#[cfg(feature = "libdeflate")]
mod libdeflate;
#[cfg(feature = "libdeflate")]
pub(crate) use self::libdeflate::Decoder;

#[cfg(not(feature = "libdeflate"))]
mod zlib_rs;
#[cfg(not(feature = "libdeflate"))]
pub(crate) use self::zlib_rs::Decoder;
