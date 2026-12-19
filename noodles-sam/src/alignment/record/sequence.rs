#[doc(hidden)]
pub enum Encoding<'a> {
    FourBitPacked(&'a [u8], usize),
    Raw(&'a [u8]),
}

/// An alignment record sequence.
pub trait Sequence {
    /// Returns whether there are any bases.
    fn is_empty(&self) -> bool;

    /// Returns the number of bases.
    fn len(&self) -> usize;

    /// Returns the base at the given index.
    fn get(&self, i: usize) -> Option<u8>;

    /// Returns an iterator over bases.
    fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_>;

    #[doc(hidden)]
    fn encoding(&self) -> Option<Encoding<'_>> {
        None
    }

    #[doc(hidden)]
    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        dst.clear();

        match self.encoding() {
            Some(Encoding::FourBitPacked(src, base_count)) => {
                clone_four_bit_packed_into_vec(src, base_count, dst);
            }
            Some(Encoding::Raw(src)) => dst.extend(src),
            None => dst.extend(self.iter()),
        }
    }
}

fn clone_four_bit_packed_into_vec(src: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    dst.reserve(base_count);

    let pair_count = base_count / 2;
    let (pairs, rest) = src.split_at(src.len().min(pair_count));

    for &n in pairs {
        let (h, l) = (decode_base(n >> 4), decode_base(n));
        dst.extend_from_slice(&[h, l]);
    }

    if !base_count.is_multiple_of(2)
        && let Some(&n) = rest.first()
    {
        let h = decode_base(n >> 4);
        dst.push(h);
    }
}

fn decode_base(n: u8) -> u8 {
    const BASE_LUT: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    BASE_LUT[usize::from(n & 0x0f)]
}

impl<'a> IntoIterator for &'a dyn Sequence {
    type Item = u8;
    type IntoIter = Box<dyn Iterator<Item = Self::Item> + 'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl Sequence for Box<dyn Sequence + '_> {
    fn is_empty(&self) -> bool {
        (**self).is_empty()
    }

    fn len(&self) -> usize {
        (**self).len()
    }

    fn get(&self, i: usize) -> Option<u8> {
        (**self).get(i)
    }

    fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_> {
        (**self).iter()
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        (**self).clone_into_vec(dst);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_into_iter() {
        struct T(Vec<u8>);

        impl Sequence for T {
            fn is_empty(&self) -> bool {
                self.0.is_empty()
            }

            fn len(&self) -> usize {
                self.0.len()
            }

            fn get(&self, i: usize) -> Option<u8> {
                self.0.get(i).copied()
            }

            fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_> {
                Box::new(self.0.iter().copied())
            }
        }

        let sequence: &dyn Sequence = &T(vec![b'N', b'D', b'L', b'S']);

        assert_eq!(
            sequence.into_iter().collect::<Vec<_>>(),
            [b'N', b'D', b'L', b'S']
        );
    }
}
