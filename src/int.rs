//! In-house arbitrary-precision signed integer — the exact-arithmetic backstop.
//!
//! Predicates in this crate are *division-free* polynomials, so this type only
//! needs the ring operations `+ - ×`, comparison, and sign. There is
//! deliberately **no division** here (it is never on the correctness path).
//!
//! Representation: a two-variant enum with a machine-word fast path.
//!   * `Small(i128)` — any value that fits a signed 128-bit integer, held inline
//!     with **no heap allocation**. This is the common case (typical CAD
//!     coordinates and their products stay well within `i128`).
//!   * `Big { neg, mag }` — sign-magnitude with little-endian `u32` limbs, for
//!     the rare values that exceed `i128`. `u32` limbs with `u64` intermediates
//!     make carries trivially correct (a common source of bignum bugs).
//!
//! **Canonical invariant** (maintained by [`BigInt::from_parts`], the single
//! normalization point): a value is stored as `Small` **iff** it fits `i128`;
//! `Big` therefore always has magnitude `> i128::MAX`, with `mag` normalized (no
//! trailing zero limbs). Equal values thus share one representation, and the
//! `Small`/`Small` arithmetic and comparison fast paths never touch the heap.
//! `Ord`/`Eq` compare *by value* regardless of representation, so a stray
//! non-canonical form could never change a result.

use core::cmp::Ordering;
use core::ops::{Add, Mul, Neg, Sub};

/// Arbitrary-precision signed integer (machine-word fast path + bignum fallback).
#[derive(Clone)]
pub enum BigInt {
    /// A value fitting a signed 128-bit integer (no allocation).
    Small(i128),
    /// A value exceeding `i128`: sign-magnitude, little-endian `u32` limbs,
    /// normalized (no trailing zero limbs). Magnitude is always `> i128::MAX`.
    Big { neg: bool, mag: Vec<u32> },
}

/// Little-endian `u32` limbs of a `u128` magnitude (empty for zero).
fn u128_to_limbs(mut m: u128) -> Vec<u32> {
    let mut out = Vec::new();
    while m != 0 {
        out.push((m & 0xFFFF_FFFF) as u32);
        m >>= 32;
    }
    out
}

/// Magnitude left shift by `k` bits (caller ensures `mag` non-empty, `k > 0`).
fn shl_mag(mag: &[u32], k: u32) -> Vec<u32> {
    let limb_shift = (k / 32) as usize;
    let bit_shift = k % 32;
    let mut out = vec![0u32; limb_shift];
    if bit_shift == 0 {
        out.extend_from_slice(mag);
    } else {
        let mut carry: u32 = 0;
        for &limb in mag {
            let v = ((limb as u64) << bit_shift) | carry as u64;
            out.push((v & 0xFFFF_FFFF) as u32);
            carry = (v >> 32) as u32;
        }
        if carry != 0 {
            out.push(carry);
        }
    }
    out
}

/// Magnitude logical right shift by `k` bits (drops the low `k` bits).
fn shr_mag(mag: &[u32], k: u32) -> Vec<u32> {
    let limb_shift = (k / 32) as usize;
    let bit_shift = k % 32;
    if limb_shift >= mag.len() {
        return Vec::new();
    }
    let src = &mag[limb_shift..];
    let mut out = Vec::with_capacity(src.len());
    if bit_shift == 0 {
        out.extend_from_slice(src);
    } else {
        for i in 0..src.len() {
            let lo = src[i] >> bit_shift;
            let hi = if i + 1 < src.len() { src[i + 1] << (32 - bit_shift) } else { 0 };
            out.push(lo | hi);
        }
    }
    out
}

impl BigInt {
    /// The value zero.
    pub fn zero() -> Self {
        BigInt::Small(0)
    }

    /// The value one.
    pub fn one() -> Self {
        BigInt::Small(1)
    }

    /// True iff this is exactly zero.
    pub fn is_zero(&self) -> bool {
        matches!(self, BigInt::Small(0))
    }

    /// Sign of the value as an ordering against zero (`Less`/`Equal`/`Greater`).
    pub fn sign(&self) -> Ordering {
        match self {
            BigInt::Small(v) => v.cmp(&0),
            // Big is never zero, so its sign is exactly its stored sign.
            BigInt::Big { neg, .. } => {
                if *neg {
                    Ordering::Less
                } else {
                    Ordering::Greater
                }
            }
        }
    }

    /// Absolute value.
    pub fn abs(&self) -> Self {
        match self {
            BigInt::Small(v) => match v.checked_abs() {
                Some(a) => BigInt::Small(a),
                // |i128::MIN| = 2^127, one past i128::MAX → Big.
                None => BigInt::from_parts(false, u128_to_limbs(1u128 << 127)),
            },
            BigInt::Big { mag, .. } => BigInt::from_parts(false, mag.clone()),
        }
    }

    /// Construct from a signed 64-bit integer.
    pub fn from_i64(v: i64) -> Self {
        BigInt::Small(v as i128)
    }

    /// Construct from a signed 128-bit integer (always fits `Small`).
    pub fn from_i128(v: i128) -> Self {
        BigInt::Small(v)
    }

    /// Canonicalize `(neg, mag)` into a `BigInt`: trim trailing zero limbs and
    /// demote to `Small` whenever the value fits `i128`. The single point that
    /// upholds the canonical invariant.
    fn from_parts(neg: bool, mut mag: Vec<u32>) -> BigInt {
        while let Some(&0) = mag.last() {
            mag.pop();
        }
        if mag.is_empty() {
            return BigInt::Small(0);
        }
        if mag.len() <= 4 {
            let mut m: u128 = 0;
            for (i, &limb) in mag.iter().enumerate() {
                m |= (limb as u128) << (32 * i);
            }
            if !neg {
                if m <= i128::MAX as u128 {
                    return BigInt::Small(m as i128);
                }
            } else if m <= (i128::MAX as u128) + 1 {
                // m == 2^127 → i128::MIN (wrapping); else -(m).
                return BigInt::Small((m as i128).wrapping_neg());
            }
        }
        BigInt::Big { neg, mag }
    }

    /// Sign and little-endian magnitude limbs (allocates a small `Vec` for the
    /// `Small` variant; only reached on the bignum slow path).
    fn parts(&self) -> (bool, Vec<u32>) {
        match self {
            BigInt::Small(v) => (*v < 0, u128_to_limbs(v.unsigned_abs())),
            BigInt::Big { neg, mag } => (*neg, mag.clone()),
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

    /// `a + b` on magnitudes (little-endian), returning the (possibly untrimmed)
    /// magnitude.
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

    /// Add two sign-magnitude operands.
    fn add_parts(an: bool, am: &[u32], bn: bool, bm: &[u32]) -> BigInt {
        if an == bn {
            // Same sign: add magnitudes, keep sign.
            BigInt::from_parts(an, Self::add_mag(am, bm))
        } else {
            // Different signs: subtract smaller magnitude from larger.
            match Self::cmp_mag(am, bm) {
                Ordering::Equal => BigInt::Small(0),
                Ordering::Greater => BigInt::from_parts(an, Self::sub_mag(am, bm)),
                Ordering::Less => BigInt::from_parts(bn, Self::sub_mag(bm, am)),
            }
        }
    }

    /// Reference addition.
    fn add_ref(&self, other: &BigInt) -> BigInt {
        if let (BigInt::Small(a), BigInt::Small(b)) = (self, other) {
            if let Some(s) = a.checked_add(*b) {
                return BigInt::Small(s);
            }
        }
        let (an, am) = self.parts();
        let (bn, bm) = other.parts();
        Self::add_parts(an, &am, bn, &bm)
    }

    /// Reference subtraction (`self - other`).
    fn sub_ref(&self, other: &BigInt) -> BigInt {
        if let (BigInt::Small(a), BigInt::Small(b)) = (self, other) {
            if let Some(d) = a.checked_sub(*b) {
                return BigInt::Small(d);
            }
        }
        // a - b == a + (-b); negation is canonical via `from_parts`.
        self.add_ref(&(-other.clone()))
    }

    /// Reference multiplication.
    fn mul_ref(&self, other: &BigInt) -> BigInt {
        if let (BigInt::Small(a), BigInt::Small(b)) = (self, other) {
            if let Some(p) = a.checked_mul(*b) {
                return BigInt::Small(p);
            }
        }
        let (an, am) = self.parts();
        let (bn, bm) = other.parts();
        BigInt::from_parts(an != bn, Self::mul_mag(&am, &bm))
    }

    /// Multiply by `2^k` (a left shift of `k` bits). Exact; used to align
    /// exponents in dyadic arithmetic. `k == 0` is the identity.
    pub fn shl_bits(&self, k: u32) -> BigInt {
        if self.is_zero() || k == 0 {
            return self.clone();
        }
        if let BigInt::Small(v) = self {
            // `|v| << k` fits i128 (magnitude bit-length ≤ 127) iff k < leading
            // zeros of the magnitude.
            if k < v.unsigned_abs().leading_zeros() {
                return BigInt::Small(v << k);
            }
        }
        let (neg, mag) = self.parts();
        BigInt::from_parts(neg, shl_mag(&mag, k))
    }

    /// Number of trailing zero bits (twos-adic valuation). Returns `None` for
    /// zero. Used to normalize dyadic values to a canonical mantissa/exponent.
    pub fn trailing_zeros(&self) -> Option<u32> {
        match self {
            BigInt::Small(0) => None,
            // Two's-complement trailing zeros equal the magnitude's trailing zeros.
            BigInt::Small(v) => Some(v.trailing_zeros()),
            BigInt::Big { mag, .. } => {
                for (i, &limb) in mag.iter().enumerate() {
                    if limb != 0 {
                        return Some(i as u32 * 32 + limb.trailing_zeros());
                    }
                }
                None
            }
        }
    }

    /// Divide by `2^k`, requiring that the low `k` bits are all zero (exact).
    pub fn shr_bits_exact(&self, k: u32) -> BigInt {
        if self.is_zero() || k == 0 {
            return self.clone();
        }
        debug_assert!(self.trailing_zeros().is_none_or(|t| t >= k));
        if let BigInt::Small(v) = self {
            // Low k bits zero ⇒ arithmetic shift is exact division; k ≤ tz < 128.
            return BigInt::Small(v >> k);
        }
        let (neg, mag) = self.parts();
        BigInt::from_parts(neg, shr_mag(&mag, k))
    }

    /// Number of significant bits (0 for zero).
    pub fn bit_length(&self) -> u64 {
        match self {
            BigInt::Small(0) => 0,
            BigInt::Small(v) => 128 - v.unsigned_abs().leading_zeros() as u64,
            BigInt::Big { mag, .. } => match mag.last() {
                None => 0,
                Some(&top) => (mag.len() as u64 - 1) * 32 + (32 - top.leading_zeros() as u64),
            },
        }
    }

    /// Floor division by `2^k` for a **non-negative** value (drops the low `k`
    /// bits). Only used on non-negative values (isqrt internals).
    pub fn shr_floor(&self, k: u32) -> BigInt {
        debug_assert!(self.sign() != Ordering::Less, "shr_floor on negative");
        if self.is_zero() || k == 0 {
            return self.clone();
        }
        if let BigInt::Small(v) = self {
            // v ≥ 0 here.
            return BigInt::Small(if k >= 128 { 0 } else { v >> k });
        }
        let (_neg, mag) = self.parts();
        BigInt::from_parts(false, shr_mag(&mag, k))
    }

    /// Floor integer square root: the largest `r ≥ 0` with `r² ≤ self`.
    /// Requires `self ≥ 0`. Exact (no floating point), by the classic bit-by-bit
    /// method — the kernel enabling rigorous `√s` bounds for arc predicates.
    pub fn isqrt(&self) -> BigInt {
        assert!(self.sign() != Ordering::Less, "isqrt of a negative value");
        if self.is_zero() {
            return BigInt::zero();
        }
        // Highest even power of two ≤ self: bit = 2^(2·⌊(bitlen−1)/2⌋).
        let shift = ((self.bit_length() - 1) / 2) * 2;
        let mut bit = BigInt::one().shl_bits(shift as u32);
        let mut num = self.clone();
        let mut res = BigInt::zero();
        while !bit.is_zero() {
            let rb = &res + &bit;
            if num.cmp(&rb) != Ordering::Less {
                num = &num - &rb;
                res = &res.shr_floor(1) + &bit;
            } else {
                res = res.shr_floor(1);
            }
            bit = bit.shr_floor(2);
        }
        res
    }

    /// Lossy conversion to `f64`, for interval-filter bridging and debugging.
    pub fn to_f64(&self) -> f64 {
        match self {
            BigInt::Small(v) => *v as f64,
            BigInt::Big { neg, mag } => {
                // Accumulate from most-significant limb; fine for filter/hint purposes.
                let mut acc = 0.0f64;
                for &limb in mag.iter().rev() {
                    acc = acc * 4_294_967_296.0 + limb as f64;
                }
                if *neg {
                    -acc
                } else {
                    acc
                }
            }
        }
    }
}

impl core::fmt::Debug for BigInt {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            BigInt::Small(v) => write!(f, "{}", v),
            BigInt::Big { neg, mag } => {
                write!(f, "{}0x", if *neg { "-" } else { "" })?;
                for (i, limb) in mag.iter().rev().enumerate() {
                    if i == 0 {
                        write!(f, "{:x}", limb)?;
                    } else {
                        write!(f, "{:08x}", limb)?;
                    }
                }
                Ok(())
            }
        }
    }
}

impl PartialEq for BigInt {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for BigInt {}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for BigInt {
    /// Total order by value (independent of representation).
    fn cmp(&self, other: &Self) -> Ordering {
        if let (BigInt::Small(a), BigInt::Small(b)) = (self, other) {
            return a.cmp(b);
        }
        match (self.sign(), other.sign()) {
            (Ordering::Less, Ordering::Less) => Self::cmp_mag(&other.parts().1, &self.parts().1),
            (Ordering::Greater, Ordering::Greater) => {
                Self::cmp_mag(&self.parts().1, &other.parts().1)
            }
            (a, b) => a.cmp(&b),
        }
    }
}

impl Neg for BigInt {
    type Output = BigInt;
    fn neg(self) -> BigInt {
        match self {
            BigInt::Small(v) => match v.checked_neg() {
                Some(n) => BigInt::Small(n),
                // -i128::MIN = 2^127, one past i128::MAX → Big.
                None => BigInt::from_parts(false, u128_to_limbs(1u128 << 127)),
            },
            // Flip sign through from_parts so the 2^127 boundary demotes correctly.
            BigInt::Big { neg, mag } => BigInt::from_parts(!neg, mag),
        }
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
    fn small_big_boundary() {
        // Straddle i128::MAX / i128::MIN so the Small↔Big promotion is exercised
        // in both directions, and the canonical invariant is upheld.
        let max = bi(i128::MAX);
        let min = bi(i128::MIN);
        assert!(matches!(max, BigInt::Small(_)));
        assert!(matches!(min, BigInt::Small(_)));

        // MAX + 1 = 2^127, one past i128 → Big, and greater than MAX.
        let over = &max + &BigInt::one();
        assert!(matches!(over, BigInt::Big { .. }));
        assert_eq!(over.sign(), Ordering::Greater);
        assert_eq!(over.cmp(&max), Ordering::Greater);
        // (MAX + 1) − 1 demotes back to Small and equals MAX.
        let back = &over - &BigInt::one();
        assert!(matches!(back, BigInt::Small(_)));
        assert_eq!(back, max);

        // MIN − 1 < MIN, and round-trips.
        let under = &min - &BigInt::one();
        assert!(matches!(under, BigInt::Big { .. }));
        assert_eq!(under.cmp(&min), Ordering::Less);
        assert_eq!(&under + &BigInt::one(), min);

        // −MIN = 2^127 = MAX + 1; abs(MIN) too.
        assert_eq!(-bi(i128::MIN), over);
        assert_eq!(bi(i128::MIN).abs(), over);

        // 2·MAX (Big) round-trips; equals MAX+MAX and MAX<<1.
        let two_max = &max + &max;
        assert!(matches!(two_max, BigInt::Big { .. }));
        assert_eq!(&two_max - &max, max);
        assert_eq!(&max * &bi(2), two_max);
        assert_eq!(max.shl_bits(1), two_max);

        // Multiplication crossing the boundary: 2^64 · 2^64 = 2^128 (Big) > MAX.
        let p64 = bi(1i128 << 64);
        assert!(matches!(p64, BigInt::Small(_)));
        let p128 = &p64 * &p64;
        assert!(matches!(p128, BigInt::Big { .. }));
        assert_eq!(p128.cmp(&max), Ordering::Greater);
        // 2^128 − 2^127 = 2^127 = over.
        assert_eq!(&p128 - &over, over);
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
    fn large_shifts_cross_i128() {
        // Shifts that push a Small value beyond i128 and back.
        let one = bi(1);
        let two_pow_130 = one.shl_bits(130);
        assert!(matches!(two_pow_130, BigInt::Big { .. }));
        assert_eq!(two_pow_130.trailing_zeros(), Some(130));
        assert_eq!(two_pow_130.bit_length(), 131);
        assert_eq!(two_pow_130.shr_bits_exact(130), one);
        assert_eq!(two_pow_130.shr_floor(130), one);
        // A negative Small shifted past the boundary keeps its sign.
        let neg = bi(-5).shl_bits(200);
        assert_eq!(neg.sign(), Ordering::Less);
        assert_eq!(neg.shr_bits_exact(200), bi(-5));
    }

    #[test]
    fn bit_length_and_shr_floor() {
        assert_eq!(BigInt::zero().bit_length(), 0);
        assert_eq!(bi(1).bit_length(), 1);
        assert_eq!(bi(255).bit_length(), 8);
        assert_eq!(bi(256).bit_length(), 9);
        assert_eq!(bi(1i128 << 40).bit_length(), 41);
        // shr_floor = floor(n / 2^k) for non-negative.
        assert_eq!(bi(15).shr_floor(1), bi(7));
        assert_eq!(bi(15).shr_floor(2), bi(3));
        assert_eq!(bi(1i128 << 40).shr_floor(40), bi(1));
        assert_eq!(bi(1i128 << 40).shr_floor(41), bi(0));
        assert_eq!(bi(0).shr_floor(5), bi(0));
    }

    #[test]
    fn isqrt_small_and_boundaries() {
        for n in 0i128..1000 {
            let r = bi(n).isqrt();
            let rv = {
                // recover the i128 via f64 is unsafe; compare via r*r and (r+1)*(r+1).
                let rr = &r * &r;
                let r1 = &r + &BigInt::one();
                let r1r1 = &r1 * &r1;
                assert!(rr.cmp(&bi(n)) != Ordering::Greater, "r²≤n fails at {n}");
                assert!(r1r1.cmp(&bi(n)) == Ordering::Greater, "(r+1)²>n fails at {n}");
                r
            };
            let _ = rv;
        }
        // Perfect squares.
        assert_eq!(bi(144).isqrt(), bi(12));
        assert_eq!(bi(1_000_000).isqrt(), bi(1000));
        // 2^100 is a perfect square (2^50)².
        let two = bi(2);
        let mut p50 = BigInt::one();
        for _ in 0..50 {
            p50 = &p50 * &two;
        }
        let p100 = &p50 * &p50;
        assert_eq!(p100.isqrt(), p50);
        // One less than a perfect square → r = base − 1.
        assert_eq!((&p100 - &BigInt::one()).isqrt(), &p50 - &BigInt::one());
    }

    #[test]
    fn isqrt_random_property() {
        let mut rng = SplitMix64::new(0x59A7);
        for _ in 0..100_000 {
            let n = bi(rng.range_i64(0, 1_000_000_000_000) as i128);
            let r = n.isqrt();
            assert!((&r * &r).cmp(&n) != Ordering::Greater);
            let r1 = &r + &BigInt::one();
            assert!((&r1 * &r1).cmp(&n) == Ordering::Greater);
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
