//! Deterministic, dependency-free pseudo-random numbers.
//!
//! `SplitMix64` (Steele, Lea and Flood, 2014): one 64-bit state word, a
//! Weyl increment and a bijective finalizer. Every stream is keyed by an
//! explicit seed, so a case is reproducible on any platform from
//! `(family, seed, case index)` alone.

/// A `SplitMix64` stream.
#[derive(Debug, Clone)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    /// A stream starting at `seed`.
    #[must_use]
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// A stream keyed by a seed and a domain label, so independent draws
    /// (the part, the probes) never share a sequence.
    #[must_use]
    pub fn keyed(seed: u64, domain: &str) -> Self {
        let mut key = seed ^ 0x9e37_79b9_7f4a_7c15;
        for byte in domain.bytes() {
            key = mix(key ^ u64::from(byte));
        }
        Self::new(key)
    }

    /// The next 64 random bits.
    pub const fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        mix(self.state)
    }

    /// A uniform draw in `[0, 1)` with 53 bits of resolution.
    #[allow(clippy::cast_precision_loss)]
    pub const fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1_u64 << 53) as f64)
    }

    /// A uniform draw in `[low, high)`.
    pub fn range(&mut self, low: f64, high: f64) -> f64 {
        (high - low).mul_add(self.next_f64(), low)
    }

    /// A uniform index in `0..len` (`0` when `len` is zero).
    #[allow(clippy::cast_possible_truncation)]
    pub fn index(&mut self, len: usize) -> usize {
        if len == 0 {
            return 0;
        }
        // `len` fits a u64 on every supported target; the product's high
        // word is a uniform index (Lemire's multiply-shift, bias < 2^-64·len).
        ((u128::from(self.next_u64()) * len as u128) >> 64) as usize
    }

    /// `true` with probability `p`.
    pub fn chance(&mut self, p: f64) -> bool {
        self.next_f64() < p
    }

    /// One element of a non-empty slice.
    pub fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.index(items.len())]
    }
}

const fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    /// The published reference sequence for seed 1234567.
    #[test]
    fn matches_the_reference_sequence() {
        let mut rng = SplitMix64::new(1_234_567);
        assert_eq!(rng.next_u64(), 6_457_827_717_110_365_317);
        assert_eq!(rng.next_u64(), 3_203_168_211_198_807_973);
        assert_eq!(rng.next_u64(), 9_817_491_932_198_370_423);
    }

    #[test]
    fn draws_stay_in_range() {
        let mut rng = SplitMix64::keyed(7, "test");
        for _ in 0..1000 {
            let x = rng.range(-2.0, 3.0);
            assert!((-2.0..3.0).contains(&x));
            assert!(rng.index(5) < 5);
        }
    }
}
