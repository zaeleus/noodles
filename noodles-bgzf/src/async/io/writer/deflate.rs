use std::{
    future::Future,
    io,
    pin::Pin,
    task::{Context, Poll},
};

use bytes::BytesMut;
use crossbeam_channel::Sender;
use pin_project_lite::pin_project;
use tokio::task::JoinHandle;

use crate::deflate::Encoder;

// (CDATA, CRC32, ISIZE)
pub type GzData = (Vec<u8>, u32, usize);

pin_project! {
    pub struct Deflate {
        #[pin]
        handle: JoinHandle<io::Result<GzData>>,
    }
}

impl Deflate {
    pub fn new(mut encoder: Encoder, encoder_tx: Sender<Encoder>, data: BytesMut) -> Self {
        Self {
            handle: tokio::task::spawn_blocking(move || {
                let mut dst = Vec::new();
                let result = encoder.encode(&data, &mut dst);

                let _ = encoder_tx.try_send(encoder);

                result.map(|crc32| (dst, crc32, data.len()))
            }),
        }
    }
}

impl Future for Deflate {
    type Output = io::Result<GzData>;

    fn poll(self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<Self::Output> {
        self.project().handle.poll(cx)?
    }
}
