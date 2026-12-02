use std::{
    future::Future,
    io,
    pin::Pin,
    task::{Context, Poll},
};

use bytes::Bytes;
use crossbeam_channel::Sender;
use pin_project_lite::pin_project;
use tokio::task::JoinHandle;

use crate::{deflate::Decoder, io::Block};

pin_project! {
    pub struct Inflate {
        #[pin]
        handle: JoinHandle<io::Result<Block>>,
    }
}

impl Inflate {
    pub(super) fn new(decoder: Decoder, decoder_tx: Sender<Decoder>, buf: Bytes) -> Self {
        Self {
            handle: tokio::task::spawn_blocking(move || inflate(decoder, decoder_tx, buf)),
        }
    }
}

impl Future for Inflate {
    type Output = io::Result<Block>;

    fn poll(self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<Self::Output> {
        self.project().handle.poll(cx)?
    }
}

fn inflate(mut decoder: Decoder, decoder_tx: Sender<Decoder>, src: Bytes) -> io::Result<Block> {
    use crate::io::reader::frame::parse_block;

    let mut block = Block::default();
    let result = parse_block(&mut decoder, &src, &mut block);

    let _ = decoder_tx.try_send(decoder);

    result.map(|_| block)
}
