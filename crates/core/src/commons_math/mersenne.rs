//! commons-math 3.6.1 `MersenneTwister` and the `BitsStreamGenerator` draws
//! over it, with the pieces `RandomDataGenerator.nextPermutation` calls:
//! `UniformIntegerDistribution.sample` and `MathArrays.shuffle` from the tail.
//!
//! Java's `int` arithmetic wraps, so every sum that may overflow is a
//! `wrapping_*`; `>>>` on an `int` is a shift of its `u32`. The state is kept
//! as `u32` words, which hold the bits of Java's `int[]`.
//! `tests::mt_table` holds five seeds and four methods to the JVM's values.

/// `BitsStreamGenerator`: every draw built from `next(bits)`.
pub trait BitsStream {
    /// `next(bits)`: the top `bits` (1 to 32) of the next word, as Java's `int`.
    fn next(&mut self, bits: u32) -> i32;

    /// `nextInt()`.
    fn next_int(&mut self) -> i32 {
        self.next(32)
    }

    /// `nextInt(n)`: a power of two takes the top bits of `next(31)`; any
    /// other `n` rejects the values where `bits - val + (n - 1)` overflows.
    ///
    /// # Panics
    ///
    /// When `n` is below 1, where Java throws `NotStrictlyPositiveException`.
    fn next_int_bound(&mut self, n: i32) -> i32 {
        assert!(
            n > 0,
            "NotStrictlyPositiveException: {n} is smaller than, or equal to, the minimum (0)"
        );
        if (n & n.wrapping_neg()) == n {
            return ((i64::from(n) * i64::from(self.next(31))) >> 31) as i32;
        }
        loop {
            let bits = self.next(31);
            let val = bits % n;
            if bits.wrapping_sub(val).wrapping_add(n - 1) >= 0 {
                return val;
            }
        }
    }

    /// `nextDouble()`: 52 bits over 2^52.
    fn next_double(&mut self) -> f64 {
        let high = i64::from(self.next(26)) << 26;
        let low = i64::from(self.next(26));
        (high | low) as f64 * f64::from_bits(0x3CB0_0000_0000_0000)
    }

    /// `nextLong()`: two words, the first high.
    fn next_long(&mut self) -> i64 {
        let high = i64::from(self.next(32)) << 32;
        let low = i64::from(self.next(32)) & 0xffff_ffff;
        high | low
    }
}

const N: usize = 624;
const M: usize = 397;
const MAG01: [u32; 2] = [0, 0x9908_b0df];

/// `MersenneTwister`: MT19937 with commons-math's seeding.
pub struct MersenneTwister {
    mt: [u32; N],
    mti: usize,
}

impl MersenneTwister {
    /// `new MersenneTwister(int)`, which `setSeed(int)` fills: the seed
    /// sign-extended to a long, then Knuth's recurrence masked to 32 bits.
    pub fn new_int(seed: i32) -> Self {
        let mut mt = [0u32; N];
        let mut long_mt = i64::from(seed);
        mt[0] = long_mt as u32;
        for (mti, word) in mt.iter_mut().enumerate().skip(1) {
            long_mt = 1_812_433_253i64
                .wrapping_mul(long_mt ^ (long_mt >> 30))
                .wrapping_add(mti as i64)
                & 0xffff_ffff;
            *word = long_mt as u32;
        }
        Self { mt, mti: N }
    }

    /// `new MersenneTwister(long)`: `setSeed(int[])` of the high and low words.
    /// Not `new_int` of the same number.
    pub fn new_long(seed: i64) -> Self {
        Self::new_array(&[((seed as u64) >> 32) as i32, seed as i32])
    }

    /// `new MersenneTwister(int[])`: `init_by_array` over `setSeed(19650218)`.
    ///
    /// # Panics
    ///
    /// On an empty seed, where Java throws `ArrayIndexOutOfBoundsException`.
    pub fn new_array(seed: &[i32]) -> Self {
        assert!(!seed.is_empty(), "a MersenneTwister seed array is empty");
        let mut this = Self::new_int(19_650_218);
        let mt = &mut this.mt;
        let mut i = 1usize;
        let mut j = 0usize;
        for _ in 0..N.max(seed.len()) {
            let l0 = i64::from(mt[i]);
            let l1 = i64::from(mt[i - 1]);
            let l = (l0 ^ (l1 ^ (l1 >> 30)).wrapping_mul(1_664_525))
                .wrapping_add(i64::from(seed[j]))
                .wrapping_add(j as i64);
            mt[i] = l as u32;
            i += 1;
            j += 1;
            if i >= N {
                mt[0] = mt[N - 1];
                i = 1;
            }
            if j >= seed.len() {
                j = 0;
            }
        }
        for _ in 0..N - 1 {
            let l0 = i64::from(mt[i]);
            let l1 = i64::from(mt[i - 1]);
            let l = (l0 ^ (l1 ^ (l1 >> 30)).wrapping_mul(1_566_083_941)).wrapping_sub(i as i64);
            mt[i] = l as u32;
            i += 1;
            if i >= N {
                mt[0] = mt[N - 1];
                i = 1;
            }
        }
        mt[0] = 0x8000_0000;
        this
    }

    /// The 624 words regenerated at once.
    fn regenerate(&mut self) {
        let mt = &mut self.mt;
        let mut mt_next = mt[0];
        for k in 0..N - M {
            let mt_curr = mt_next;
            mt_next = mt[k + 1];
            let y = (mt_curr & 0x8000_0000) | (mt_next & 0x7fff_ffff);
            mt[k] = mt[k + M] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
        }
        for k in N - M..N - 1 {
            let mt_curr = mt_next;
            mt_next = mt[k + 1];
            let y = (mt_curr & 0x8000_0000) | (mt_next & 0x7fff_ffff);
            mt[k] = mt[k + M - N] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
        }
        let y = (mt_next & 0x8000_0000) | (mt[0] & 0x7fff_ffff);
        mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
        self.mti = 0;
    }
}

impl BitsStream for MersenneTwister {
    fn next(&mut self, bits: u32) -> i32 {
        if self.mti >= N {
            self.regenerate();
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        (y >> (32 - bits)) as i32
    }
}

/// `new UniformIntegerDistribution(rng, lower, upper).sample()`: building the
/// distribution draws nothing; a range over 2^31 wide rejects `nextInt()`.
///
/// # Panics
///
/// When `lower > upper`, where Java throws `NumberIsTooLargeException`.
pub fn uniform_integer_sample(rng: &mut impl BitsStream, lower: i32, upper: i32) -> i32 {
    assert!(
        lower <= upper,
        "NumberIsTooLargeException: {lower} > {upper}"
    );
    let max = upper.wrapping_sub(lower).wrapping_add(1);
    if max <= 0 {
        loop {
            let r = rng.next_int();
            if r >= lower && r <= upper {
                return r;
            }
        }
    }
    lower.wrapping_add(rng.next_int_bound(max))
}

/// `MathArrays.shuffle(list, 0, Position.TAIL, rng)`: from the last index
/// down, each swapped with a uniform index at or below it; index 0 draws
/// nothing.
pub fn shuffle_tail(list: &mut [i32], rng: &mut impl BitsStream) {
    for i in (0..list.len()).rev() {
        let target = if i == 0 {
            0
        } else {
            uniform_integer_sample(rng, 0, i as i32) as usize
        };
        list.swap(target, i);
    }
}

/// `new RandomDataGenerator(rng).nextPermutation(n, k)`: `0..n` shuffled from
/// the tail, the first `k` kept.
///
/// # Panics
///
/// When `k` is 0 or above `n`, where Java throws.
pub fn next_permutation(rng: &mut impl BitsStream, n: usize, k: usize) -> Vec<i32> {
    assert!(k > 0 && k <= n, "nextPermutation({n}, {k})");
    let mut index: Vec<i32> = (0..n as i32).collect();
    shuffle_tail(&mut index, rng);
    index.truncate(k);
    index
}
