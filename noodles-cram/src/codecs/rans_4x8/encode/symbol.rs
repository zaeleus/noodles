use crate::codecs::rans_4x8::{LOWER_BOUND, NORMALIZATION_BITS};

const SCALE: u32 = 1 << NORMALIZATION_BITS;

const RECIPROCAL_FREQUENCIES: [u32; 4096] = build_reciprocal_frequencies();

#[derive(Clone, Copy, Default)]
pub(super) struct Symbol {
    upper_bound: u32,
    reciprocal_frequency: u32,
    bias: u16,
    complement_frequency: u16,
    reciprocal_shift: u16,
}

impl Symbol {
    pub(super) fn new(frequency: u16, cumulative_frequency: u16) -> Self {
        let f = u32::from(frequency);
        let upper_bound = (LOWER_BOUND >> 4) * f;
        let complement_frequency = (SCALE - f) as u16;

        let (reciprocal_shift, bias) = if frequency == 1 {
            let bias = cumulative_frequency + (SCALE - 1) as u16;
            (32, bias)
        } else {
            // shift = ceil(log2(f))
            let shift = u32::BITS - (f - 1).leading_zeros();
            let reciprocal_shift = (shift - 1 + 32) as u16;
            (reciprocal_shift, cumulative_frequency)
        };

        Self {
            upper_bound,
            reciprocal_frequency: RECIPROCAL_FREQUENCIES[f as usize],
            bias,
            complement_frequency,
            reciprocal_shift,
        }
    }

    pub(super) fn upper_bound(&self) -> u32 {
        self.upper_bound
    }

    pub(super) fn step(&self, s: u32) -> u32 {
        let q =
            ((u64::from(s) * u64::from(self.reciprocal_frequency)) >> self.reciprocal_shift) as u32;

        s + q * u32::from(self.complement_frequency) + u32::from(self.bias)
    }
}

const fn build_reciprocal_frequencies() -> [u32; 4096] {
    let mut table = [0; 4096];
    table[1] = u32::MAX;

    let mut f = 2;

    while f < 4096 {
        // shift = ceil(log2(f))
        let shift = u32::BITS - ((f as u32) - 1).leading_zeros();
        table[f] = (1u64 << (shift + 31)).div_ceil(f as u64) as u32;
        f += 1;
    }

    table
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_step() {
        fn state_step(s: u32, f: u16, g: u16) -> u32 {
            let (q, r) = (s / u32::from(f), s % u32::from(f));
            (q << NORMALIZATION_BITS) + r + u32::from(g)
        }

        let cumulative_frequency = 13;

        for f in 1..(SCALE as u16) {
            let sym = Symbol::new(f, cumulative_frequency);
            let upper_bound = sym.upper_bound();

            for s in [upper_bound >> 8, upper_bound - 1] {
                assert_eq!(sym.step(s), state_step(s, f, cumulative_frequency));
            }
        }
    }
}
