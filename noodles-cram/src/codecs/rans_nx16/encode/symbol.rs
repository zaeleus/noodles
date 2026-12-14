use crate::codecs::rans_nx16::LOWER_BOUND;

const NORMALIZATION_BITS: u32 = 12;
const SCALE: usize = 1 << NORMALIZATION_BITS;

static RECIPROCAL_FREQUENCIES: [u32; SCALE + 1] = build_reciprocal_frequencies();
static RECIPROCAL_SHIFTS: [u8; SCALE + 1] = build_reciprocal_shifts();

#[derive(Clone, Copy, Default)]
pub(super) struct Symbol {
    upper_bound: u32,
    reciprocal_frequency: u32,
    bias: u16,
    complement_frequency: u16,
    reciprocal_shift: u8,
}

impl Symbol {
    pub(super) fn new(frequency: u16, cumulative_frequency: u16) -> Self {
        let upper_bound = ((LOWER_BOUND >> NORMALIZATION_BITS) << 16) * u32::from(frequency);

        let f = usize::from(frequency);
        let complement_frequency = (SCALE - f) as u16;

        let bias = if frequency == 1 {
            cumulative_frequency + (SCALE - 1) as u16
        } else {
            cumulative_frequency
        };

        Self {
            upper_bound,
            reciprocal_frequency: RECIPROCAL_FREQUENCIES[f],
            bias,
            complement_frequency,
            reciprocal_shift: RECIPROCAL_SHIFTS[f],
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

const fn build_reciprocal_frequencies() -> [u32; SCALE + 1] {
    let mut table = [0; SCALE + 1];
    table[1] = u32::MAX;

    let mut f = 2;

    while f < SCALE {
        let shift = ceil_log2(f as u32);
        table[f] = (1u64 << (shift + 31)).div_ceil(f as u64) as u32;
        f += 1;
    }

    table
}

const fn build_reciprocal_shifts() -> [u8; SCALE + 1] {
    let mut table = [0; SCALE + 1];
    table[1] = 32;

    let mut f = 2;

    while f < SCALE {
        let shift = ceil_log2(f as u32);
        table[f] = (shift - 1 + 32) as u8;
        f += 1;
    }

    table
}

const fn ceil_log2(f: u32) -> u32 {
    u32::BITS - (f - 1).leading_zeros()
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

        for f in 1..=(SCALE as u16) {
            let cumulative_frequency = if f == SCALE as u16 { 0 } else { 13 };
            let sym = Symbol::new(f, cumulative_frequency);
            let upper_bound = ((LOWER_BOUND >> NORMALIZATION_BITS) << 16) * u32::from(f);

            for s in [LOWER_BOUND, upper_bound - 1] {
                assert_eq!(sym.step(s), state_step(s, f, cumulative_frequency));
            }
        }
    }
}
