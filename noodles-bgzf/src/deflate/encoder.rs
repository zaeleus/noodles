#[cfg(feature = "libdeflate")]
pub(super) mod libdeflate;
#[cfg(feature = "libdeflate")]
pub(crate) use self::libdeflate::Encoder;

#[cfg(not(feature = "libdeflate"))]
pub(super) mod zlib_rs;
#[cfg(not(feature = "libdeflate"))]
pub(crate) use self::zlib_rs::Encoder;
