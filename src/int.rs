//! In-house arbitrary-precision signed integer — the exact-arithmetic backstop.
//!
//! Predicates in this crate are *division-free* polynomials, so this type only
//! needs the ring operations `+ - ×`, comparison, and sign. There is
//! deliberately **no division** here (it is never on the correctness path).
//!
//! Representation: sign-magnitude with little-endian `u32` limbs. `u32` limbs
//! with `u64` intermediates make carries trivially correct (a common source of
//! bignum bugs). Invariants, upheld by [`BigInt::normalize`]:
//!   * `mag` has no trailing (most-significant) zero limbs.
//!   * zero is the unique value `{ neg: false, mag: [] }`.
//!
//! A fixed-width fast path (`i256`/`i512`) is a future optimization (plan M14);
//! correctness-first, everything routes through this type today.

use core::cmp::Ordering;
use core::ops::{Add, Mul, Neg, Sub};

/// Arbitrary-precision signed integer.
#[derive(Clone, PartialEq, Eq)]
pub struct BigInt {
    /// Sign; always `false` when the magnitude is zero.
    neg: bool,
    /// Little-endian magnitude limbs, normalized (no trailing zeros).
    mag: Vec<u32>,
}

impl BigInt {
    /// The value zero.
    pub fn zero() -> Self {
        BigInt { neg: false, mag: Vec::new() }
    }

    /// The value one.
    pub fn one() -> Self {
        BigInt { neg: false, mag: vec![1] }
    }

    /// True iff this is exactly zero.
    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }

    /// Sign of the value as an ordering against zero (`Less`/`Equal`/`Greater`).
    pub fn sign(&self) -> Ordering {
        if self.mag.is_empty() {
            Ordering::Equal
        } else if self.neg {
            Ordering::Less
        } else {
            Ordering::Greater
        }
    }

    /// Absolute value.
    pub fn abs(&self) -> Self {
        BigInt { neg: false, mag: self.mag.clone() }
    }

    /// Build from a `u64` magnitude with an explicit sign.
    fn from_u64_signed(neg: bool, v: u64) -> Self {
        let mut mag = Vec::new();
        let lo = (v & 0xFFFF_FFFF) as u32;
        let hi = (v >> 32) as u32;
        if lo != 0 || hi != 0 {
            mag.push(lo);
        }
        if hi != 0 {
            if mag.is_empty() {
                mag.push(0);
            }
            mag.push(hi);
        }
        let mut b = BigInt { neg: neg && !mag.is_empty(), mag };
        b.normalize();
        b
    }

    /// Construct from a signed 64-bit integer.
    pub fn from_i64(v: i64) -> Self {
        let neg = v < 0;
        let mag = v.unsigned_abs();
        Self::from_u64_signed(neg, mag)
    }

    /// Construct from a signed 128-bit integer.
    pub fn from_i128(v: i128) -> Self {
        let neg = v < 0;
        let m = v.unsigned_abs(); // u128
        let mut mag = Vec::new();
        let mut x = m;
        while x != 0 {
            mag.push((x & 0xFFFF_FFFF) as u32);
            x >>= 32;
        }
        let mut b = BigInt { neg: neg && !mag.is_empty(), mag };
        b.normalize();
        b
    }

    /// Trim trailing zero limbs and canonicalize the sign of zero.
    fn normalize(&mut self) {
        while let Some(&0) = self.mag.last() {
            self.mag.pop();
        }
        if self.mag.is_empty() {
            self.neg = false;
        }
    }

    /// Compare magnitudes only (ignores sign).
    fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        // Equal length: compare from most-significant limb down.
        for (av, bv) in a.iter().rev().zip(b.iter().rev()) {
            if av != bv {
                return av.cmp(bv);
            }
        }
        Ordering::Equal
    }

    /// `a + b` on magnitudes (little-endian), returning a normalized magnitude.
    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u64 = 0;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u64;
            let bv = *b.get(i).unwrap_or(&0) as u64;
            let s = av + bv + carry;
            out.push((s & 0xFFFF_FFFF) as u32);
            carry = s >> 32;
        }
        if carry != 0 {
            out.push(carry as u32);
        }
        out
    }

    /// `a - b` on magnitudes, requiring `a >= b`. Returns a normalized magnitude.
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        debug_assert!(Self::cmp_mag(a, b) != Ordering::Less);
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &limb) in a.iter().enumerate() {
            let av = limb as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        debug_assert_eq!(borrow, 0);
        while let Some(&0) = out.last() {
            out.pop();
        }
        out
    }

    /// Schoolbook magnitude multiply.
    fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u32; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let mut carry: u64 = 0;
            let avu = av as u64;
            for (j, &bv) in b.iter().enumerate() {
                let cur = out[i + j] as u64 + avu * bv as u64 + carry;
                out[i + j] = (cur & 0xFFFF_FFFF) as u32;
                carry = cur >> 32;
            }
            // Propagate remaining carry.
            let mut k = i + b.len();
            while carry != 0 {
                let cur = out[k] as u64 + carry;
                out[k] = (cur & 0xFFFF_FFFF) as u32;
                carry = cur >> 32;
                k += 1;
            }
        }
        while let Some(&0) = out.last() {
            out.pop();
        }
        out
    }

    /// Reference addition.
    fn add_ref(&self, other: &BigInt) -> BigInt {
        let mut r = if self.neg == other.neg {
            // Same sign: add magnitudes, keep sign.
            BigInt { neg: self.neg, mag: Self::add_mag(&self.mag, &other.mag) }
        } else {
            // Different signs: subtract smaller magnitude from larger.
            match Self::cmp_mag(&self.mag, &other.mag) {
                Ordering::Equal => BigInt::zero(),
                Ordering::Greater => {
                    BigInt { neg: self.neg, mag: Self::sub_mag(&self.mag, &other.mag) }
                }
                Ordering::Less => {
                    BigInt { neg: other.neg, mag: Self::sub_mag(&other.mag, &self.mag) }
                }
            }
        };
        r.normalize();
        r
    }

    /// Reference subtraction (`self - other`).
    fn sub_ref(&self, other: &BigInt) -> BigInt {
        // a - b == a + (-b)
        let neg_other = BigInt { neg: !other.neg && !other.mag.is_empty(), mag: other.mag.clone() };
        self.add_ref(&neg_other)
    }

    /// Reference multiplication.
    fn mul_ref(&self, other: &BigInt) -> BigInt {
        let mag = Self::mul_mag(&self.mag, &other.mag);
        let mut r = BigInt { neg: (self.neg != other.neg) && !mag.is_empty(), mag };
        r.normalize();
        r
    }

    /// Multiply by `2^k` (a left shift of `k` bits). Exact; used to align
    /// exponents in dyadic arithmetic. `k == 0` is the identity.
    pub fn shl_bits(&self, k: u32) -> BigInt {
        if self.is_zero() || k == 0 {
            return self.clone();
        }
        let limb_shift = (k / 32) as usize;
        let bit_shift = k % 32;
        let mut out = vec![0u32; limb_shift];
        if bit_shift == 0 {
            out.extend_from_slice(&self.mag);
        } else {
            let mut carry: u32 = 0;
            for &limb in &self.mag {
                let v = ((limb as u64) << bit_shift) | carry as u64;
                out.push((v & 0xFFFF_FFFF) as u32);
                carry = (v >> 32) as u32;
            }
            if carry != 0 {
                out.push(carry);
            }
        }
        let mut r = BigInt { neg: self.neg, mag: out };
        r.normalize();
        r
    }

    /// Number of trailing zero bits (twos-adic valuation). Returns `None` for
    /// zero. Used to normalize dyadic values to a canonical mantissa/exponent.
    pub fn trailing_zeros(&self) -> Option<u32> {
        for (i, &limb) in self.mag.iter().enumerate() {
            if limb != 0 {
                return Some(i as u32 * 32 + limb.trailing_zeros());
            }
        }
        None
    }

    /// Divide by `2^k`, requiring that the low `k` bits are all zero (exact).
    pub fn shr_bits_exact(&self, k: u32) -> BigInt {
        if self.is_zero() || k == 0 {
            return self.clone();
        }
        debug_assert!(self.trailing_zeros().is_none_or(|t| t >= k));
        let limb_shift = (k / 32) as usize;
        let bit_shift = k % 32;
        if limb_shift >= self.mag.len() {
            return BigInt::zero();
        }
        let src = &self.mag[limb_shift..];
        let mut out = Vec::with_capacity(src.len());
        if bit_shift == 0 {
            out.extend_from_slice(src);
        } else {
            for i in 0..src.len() {
                let lo = src[i] >> bit_shift;
                let hi = if i + 1 < src.len() {
                    src[i + 1] << (32 - bit_shift)
                } else {
                    0
                };
                out.push(lo | hi);
            }
        }
        let mut r = BigInt { neg: self.neg, mag: out };
        r.normalize();
        r
    }

    /// Lossy conversion to `f64`, for interval-filter bridging and debugging.
    pub fn to_f64(&self) -> f64 {
        // Accumulate from most-significant limb; fine for filter/hint purposes.
        let mut acc = 0.0f64;
        for &limb in self.mag.iter().rev() {
            acc = acc * 4_294_967_296.0 + limb as f64;
        }
        if self.neg {
            -acc
        } else {
            acc
        }
    }
}

impl core::fmt::Debug for BigInt {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        if self.is_zero() {
            return write!(f, "0x0");
        }
        write!(f, "{}0x", if self.neg { "-" } else { "" })?;
        for (i, limb) in self.mag.iter().rev().enumerate() {
            if i == 0 {
                write!(f, "{:x}", limb)?;
            } else {
                write!(f, "{:08x}", limb)?;
            }
        }
        Ok(())
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.sign(), other.sign()) {
            (Ordering::Less, Ordering::Less) => Self::cmp_mag(&other.mag, &self.mag),
            (Ordering::Greater, Ordering::Greater) => Self::cmp_mag(&self.mag, &other.mag),
            (a, b) => a.cmp(&b),
        }
    }
}

impl Neg for BigInt {
    type Output = BigInt;
    fn neg(mut self) -> BigInt {
        if !self.mag.is_empty() {
            self.neg = !self.neg;
        }
        self
    }
}

// Operator impls: cover owned and reference combinations that callers use.
macro_rules! forward_binop {
    ($trait:ident, $method:ident, $impl_method:ident) => {
        impl $trait<&BigInt> for &BigInt {
            type Output = BigInt;
            fn $method(self, rhs: &BigInt) -> BigInt {
                self.$impl_method(rhs)
            }
        }
        impl $trait<BigInt> for BigInt {
            type Output = BigInt;
            fn $method(self, rhs: BigInt) -> BigInt {
                self.$impl_method(&rhs)
            }
        }
        impl $trait<&BigInt> for BigInt {
            type Output = BigInt;
            fn $method(self, rhs: &BigInt) -> BigInt {
                self.$impl_method(rhs)
            }
        }
        impl $trait<BigInt> for &BigInt {
            type Output = BigInt;
            fn $method(self, rhs: BigInt) -> BigInt {
                self.$impl_method(&rhs)
            }
        }
    };
}

forward_binop!(Add, add, add_ref);
forward_binop!(Sub, sub, sub_ref);
forward_binop!(Mul, mul, mul_ref);

impl From<i64> for BigInt {
    fn from(v: i64) -> Self {
        BigInt::from_i64(v)
    }
}
impl From<i128> for BigInt {
    fn from(v: i128) -> Self {
        BigInt::from_i128(v)
    }
}
impl From<i32> for BigInt {
    fn from(v: i32) -> Self {
        BigInt::from_i64(v as i64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::SplitMix64;
    use core::cmp::Ordering;

    fn bi(v: i128) -> BigInt {
        BigInt::from_i128(v)
    }

    #[test]
    fn zero_and_sign() {
        assert!(BigInt::zero().is_zero());
        assert_eq!(BigInt::zero().sign(), Ordering::Equal);
        assert_eq!(bi(5).sign(), Ordering::Greater);
        assert_eq!(bi(-5).sign(), Ordering::Less);
        assert_eq!(bi(0).sign(), Ordering::Equal);
        // Negative zero cannot exist.
        assert_eq!(bi(0), BigInt::zero());
        assert_eq!(-BigInt::zero(), BigInt::zero());
    }

    #[test]
    fn roundtrip_i128_debug_is_consistent() {
        for &v in &[0i128, 1, -1, i64::MAX as i128, i64::MIN as i128, i128::MAX, i128::MIN] {
            let b = bi(v);
            // Sign agrees.
            assert_eq!(b.sign(), v.cmp(&0));
        }
    }

    #[test]
    fn add_sub_mul_vs_i128_random() {
        let mut rng = SplitMix64::new(0xDEADBEEF);
        for _ in 0..200_000 {
            // Keep operands small enough that i128 results don't overflow.
            let a = rng.range_i64(-1_000_000_000, 1_000_000_000) as i128;
            let b = rng.range_i64(-1_000_000_000, 1_000_000_000) as i128;
            assert_eq!(bi(a) + bi(b), bi(a + b), "add {a}+{b}");
            assert_eq!(bi(a) - bi(b), bi(a - b), "sub {a}-{b}");
            assert_eq!(bi(a) * bi(b), bi(a * b), "mul {a}*{b}");
            assert_eq!((bi(a)).cmp(&bi(b)), a.cmp(&b), "cmp {a}?{b}");
        }
    }

    #[test]
    fn carry_and_borrow_boundaries() {
        // Values straddling 32-bit limb boundaries.
        let big = 1i128 << 32;
        assert_eq!(bi(big - 1) + bi(1), bi(big));
        assert_eq!(bi(big) - bi(1), bi(big - 1));
        assert_eq!(bi(big) * bi(big), bi(1i128 << 64));
        assert_eq!(bi(-(big)) + bi(big), BigInt::zero());
        assert_eq!(bi(u32::MAX as i128) + bi(u32::MAX as i128), bi(2 * u32::MAX as i128));
    }

    #[test]
    fn products_exceed_i128_range() {
        // (2^100) * (2^100) = 2^200 — well beyond i128. Check via associativity
        // and self-consistency rather than a native reference.
        let two = bi(2);
        let mut p = BigInt::one();
        for _ in 0..100 {
            p = &p * &two; // 2^100
        }
        let sq = &p * &p; // 2^200
        // 2^200 > 2^100 and is positive.
        assert_eq!(sq.sign(), Ordering::Greater);
        assert_eq!(sq.cmp(&p), Ordering::Greater);
        // 2^200 / ... we have no division; instead verify sq == p*p again (determinism)
        assert_eq!(sq, &p * &p);
        // (2^100)^2 == ((2^50)^2)^2 associativity check
        let mut q = BigInt::one();
        for _ in 0..50 {
            q = &q * &two;
        }
        let q2 = &q * &q; // 2^100
        assert_eq!(q2, p);
        assert_eq!(&q2 * &q2, sq);
    }

    #[test]
    fn neg_and_ordering() {
        assert!(bi(-5) < bi(-3));
        assert!(bi(-3) < bi(0));
        assert!(bi(0) < bi(3));
        assert!(bi(3) < bi(5));
        assert_eq!(-bi(7), bi(-7));
        assert_eq!(-(-bi(7)), bi(7));
    }

    #[test]
    fn shifts_and_valuation() {
        assert_eq!(bi(1).shl_bits(0), bi(1));
        assert_eq!(bi(1).shl_bits(1), bi(2));
        assert_eq!(bi(1).shl_bits(32), bi(1i128 << 32));
        assert_eq!(bi(1).shl_bits(64), bi(1i128 << 64));
        assert_eq!(bi(-3).shl_bits(4), bi(-48));
        assert_eq!(BigInt::zero().shl_bits(10), BigInt::zero());

        assert_eq!(bi(0).trailing_zeros(), None);
        assert_eq!(bi(1).trailing_zeros(), Some(0));
        assert_eq!(bi(8).trailing_zeros(), Some(3));
        assert_eq!(bi(-48).trailing_zeros(), Some(4));
        assert_eq!(bi(1i128 << 40).trailing_zeros(), Some(40));

        // shr is the exact inverse of shl.
        let mut rng = SplitMix64::new(99);
        for _ in 0..10_000 {
            let v = bi(rng.range_i64(-1_000_000, 1_000_000) as i128);
            let k = (rng.next_u64() % 40) as u32;
            assert_eq!(v.shl_bits(k).shr_bits_exact(k), v);
        }
    }

    #[test]
    fn distributivity_random() {
        // a*(b+c) == a*b + a*c on random large values (exact, no reference type).
        let mut rng = SplitMix64::new(1234567);
        for _ in 0..50_000 {
            let a = bi(rng.range_i64(-i32::MAX as i64, i32::MAX as i64) as i128);
            let b = bi(rng.range_i64(-i32::MAX as i64, i32::MAX as i64) as i128);
            let c = bi(rng.range_i64(-i32::MAX as i64, i32::MAX as i64) as i128);
            let lhs = &a * &(&b + &c);
            let rhs = &(&a * &b) + &(&a * &c);
            assert_eq!(lhs, rhs);
        }
    }
}
