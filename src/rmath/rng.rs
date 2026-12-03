//! R's default uniform RNG: Mersenne-Twister as implemented in R 4.6.2
//! (src/main/RNG.c), including `set.seed()` scrambling and `fixup()`.

const N: usize = 624;
const M: usize = 397;
const MATRIX_A: u32 = 0x9908b0df;
const UPPER_MASK: u32 = 0x80000000;
const LOWER_MASK: u32 = 0x7fffffff;
const I2_32M1: f64 = 2.328306437080797e-10; // 1/(2^32 - 1)

pub struct RRng {
    /// `dummy[0]` is `mti`; `dummy[1..=624]` is the state vector `mt`, exactly as
    /// in R's `.Random.seed[-1]`.
    dummy: [u32; N + 1],
    /// Number of `unif_rand()` calls made (diagnostics only).
    pub draws: u64,
}

impl RRng {
    /// Equivalent of `set.seed(seed)` with `kind = "Mersenne-Twister"`.
    pub fn set_seed(seed: i32) -> Self {
        let mut s = seed as u32;
        // Initial scrambling
        for _ in 0..50 {
            s = s.wrapping_mul(69069).wrapping_add(1);
        }
        let mut dummy = [0u32; N + 1];
        for slot in dummy.iter_mut() {
            s = s.wrapping_mul(69069).wrapping_add(1);
            *slot = s;
        }
        // FixupSeeds(MERSENNE_TWISTER, initial = 1)
        dummy[0] = 624;
        // The all-zero check cannot trigger after the LCG fill.
        RRng { dummy, draws: 0 }
    }

    /// `.Random.seed[-1]` as R would store it (for tests).
    pub fn state(&self) -> &[u32; N + 1] {
        &self.dummy
    }

    fn mt_sgenrand(&mut self, mut seed: u32) {
        for i in 0..N {
            let mut v = seed & 0xffff0000;
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            v |= (seed & 0xffff0000) >> 16;
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            self.dummy[1 + i] = v;
        }
        self.dummy[0] = N as u32;
    }

    #[inline]
    fn mt_genrand(&mut self) -> f64 {
        let mag01 = [0u32, MATRIX_A];
        let mut mti = self.dummy[0] as usize;
        if mti >= N {
            if mti == N + 1 {
                self.mt_sgenrand(4357);
            }
            let mt = &mut self.dummy[1..];
            let mut kk = 0;
            while kk < N - M {
                let y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ mag01[(y & 1) as usize];
                kk += 1;
            }
            while kk < N - 1 {
                let y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ mag01[(y & 1) as usize];
                kk += 1;
            }
            let y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ mag01[(y & 1) as usize];
            mti = 0;
        }
        let mut y = self.dummy[1 + mti];
        mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        y ^= y >> 18;
        self.dummy[0] = mti as u32;
        (y as f64) * 2.3283064365386963e-10
    }

    /// `unif_rand()` (Mersenne-Twister branch, including `fixup`).
    #[inline]
    pub fn unif_rand(&mut self) -> f64 {
        self.draws += 1;
        let x = self.mt_genrand();
        if x <= 0.0 {
            return 0.5 * I2_32M1;
        }
        if (1.0 - x) <= 0.0 {
            return 1.0 - 0.5 * I2_32M1;
        }
        x
    }
}
