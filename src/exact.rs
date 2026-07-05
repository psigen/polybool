//! Exact dyadic value: `m · 2^e` with `m: BigInt`, `e: i32`.
//!
//! This is the exact number type on the *topology* path. It represents **every**
//! `f64` exactly (an `f64` is a dyadic rational `mantissa · 2^exp`) and every
//! integer exactly (`e == 0`). It supports the ring operations `+ − ×`, sign,
//! and comparison — all that predicates need — with **no division**.
//!
//! When inputs are integers/fixed-point, every value stays at `e == 0`, i.e. a
//! pure [`BigInt`]; the exponent only ever becomes non-zero to represent the
//! fractional part of `f64` inputs. Products and sums never lose information, so
//! predicate signs are always exact.

use crate::int::BigInt;
use core::cmp::Ordering;
use core::ops::{Add, Mul, Neg, Sub};

/// An exact dyadic rational `mantissa · 2^exp`.
///
/// Not kept in a unique canonical form by default (mantissa may carry trailing
/// zero bits); [`Exact::normalized`] produces the canonical odd-mantissa form
/// when a stable representation is wanted (e.g. hashing). Arithmetic and
/// comparison do not require canonical form.
#[derive(Clone)]
pub struct Exact {
    mantissa: BigInt,
    exp: i32,
}

impl Exact {
    /// Construct `mantissa · 2^exp`.
    pub fn new(mantissa: BigInt, exp: i32) -> Self {
        Exact { mantissa, exp }
    }

    /// Zero.
    pub fn zero() -> Self {
        Exact { mantissa: BigInt::zero(), exp: 0 }
    }

    /// One.
    pub fn one() -> Self {
        Exact { mantissa: BigInt::one(), exp: 0 }
    }

    /// From an exact integer (`e = 0`).
    pub fn from_bigint(m: BigInt) -> Self {
        Exact { mantissa: m, exp: 0 }
    }

    /// From a signed 64-bit integer.
    pub fn from_i64(v: i64) -> Self {
        Exact { mantissa: BigInt::from_i64(v), exp: 0 }
    }

    /// From an `f64`, **exactly**. Panics on NaN/∞ — callers validate inputs
    /// before reaching the exact path.
    pub fn from_f64(x: f64) -> Self {
        assert!(x.is_finite(), "Exact::from_f64 requires a finite value");
        if x == 0.0 {
            return Exact::zero();
        }
        let bits = x.to_bits();
        let sign = (bits >> 63) & 1;
        let raw_exp = ((bits >> 52) & 0x7FF) as i64;
        let frac = bits & 0x000F_FFFF_FFFF_FFFF;
        let (mant_u, exp) = if raw_exp == 0 {
            // Subnormal: value = frac · 2^(-1074).
            (frac, -1074i64)
        } else {
            // Normal: value = (2^52 + frac) · 2^(raw_exp - 1075).
            (frac | 0x0010_0000_0000_0000, raw_exp - 1075)
        };
        let mut m = BigInt::from_i128(mant_u as i128);
        if sign == 1 {
            m = -m;
        }
        Exact { mantissa: m, exp: exp as i32 }
    }

    /// Is this exactly zero?
    pub fn is_zero(&self) -> bool {
        self.mantissa.is_zero()
    }

    /// Sign as an ordering against zero.
    pub fn sign(&self) -> Ordering {
        self.mantissa.sign()
    }

    /// Align two values to a common exponent, returning `(m_self, m_other, exp)`
    /// where `self = m_self · 2^exp` and `other = m_other · 2^exp`. The common
    /// exponent is `min(self.exp, other.exp)` (shift the larger-exponent
    /// mantissa up so no bits are lost).
    fn align(&self, other: &Exact) -> (BigInt, BigInt, i32) {
        if self.mantissa.is_zero() {
            return (BigInt::zero(), other.mantissa.clone(), other.exp);
        }
        if other.mantissa.is_zero() {
            return (self.mantissa.clone(), BigInt::zero(), self.exp);
        }
        match self.exp.cmp(&other.exp) {
            Ordering::Equal => (self.mantissa.clone(), other.mantissa.clone(), self.exp),
            Ordering::Less => {
                let shift = (other.exp - self.exp) as u32;
                (self.mantissa.clone(), other.mantissa.shl_bits(shift), self.exp)
            }
            Ordering::Greater => {
                let shift = (self.exp - other.exp) as u32;
                (self.mantissa.shl_bits(shift), other.mantissa.clone(), other.exp)
            }
        }
    }

    fn add_ref(&self, other: &Exact) -> Exact {
        let (a, b, e) = self.align(other);
        Exact { mantissa: a + b, exp: e }
    }

    fn sub_ref(&self, other: &Exact) -> Exact {
        let (a, b, e) = self.align(other);
        Exact { mantissa: a - b, exp: e }
    }

    fn mul_ref(&self, other: &Exact) -> Exact {
        let mantissa = &self.mantissa * &other.mantissa;
        let exp = self.exp + other.exp;
        // Opportunistically strip a large run of trailing zero bits (value-
        // preserving: `m·2^e == (m >> tz)·2^(e+tz)` when the low `tz` bits are
        // zero). This keeps mantissas — and hence every downstream product —
        // smaller, and synergizes with the small-integer `BigInt` fast path by
        // pulling products back under `i128`. Gated on a worthwhile run so tight
        // mantissas aren't churned.
        match mantissa.trailing_zeros() {
            Some(tz) if tz >= 32 => Exact { mantissa: mantissa.shr_bits_exact(tz), exp: exp + tz as i32 },
            _ => Exact { mantissa, exp },
        }
    }

    /// Canonical odd-mantissa form (strips shared factors of two). Useful for
    /// equality-by-value / hashing; not required for arithmetic.
    pub fn normalized(&self) -> Exact {
        if self.mantissa.is_zero() {
            return Exact::zero();
        }
        match self.mantissa.trailing_zeros() {
            Some(0) | None => self.clone(),
            Some(tz) => Exact {
                mantissa: self.mantissa.shr_bits_exact(tz),
                exp: self.exp + tz as i32,
            },
        }
    }

    /// Exact halving (`self / 2`).
    pub fn half(&self) -> Exact {
        Exact { mantissa: self.mantissa.clone(), exp: self.exp - 1 }
    }

    /// Rigorous dyadic bounds on `√self`: `(lo, hi)` with `lo ≤ √self ≤ hi` and
    /// `hi − lo ≤ 2^-k` (possibly tighter). Requires `self ≥ 0`. Exact, via
    /// `BigInt::isqrt` on the integer representation — NOT via `to_f64` (which
    /// chains roundings at extreme exponents and is unsound for bounds).
    pub fn sqrt_bounds(&self, k: u32) -> (Exact, Exact) {
        assert!(self.sign() != Ordering::Less, "sqrt_bounds of negative");
        if self.is_zero() {
            return (Exact::zero(), Exact::zero());
        }
        // Need exp + 2·keff ≥ 0 so self·2^(2keff) is an integer.
        let keff = if self.exp < 0 {
            k.max(((-self.exp) as u32).div_ceil(2))
        } else {
            k
        };
        let shift = self.exp + 2 * (keff as i32);
        debug_assert!(shift >= 0);
        let n = self.mantissa.shl_bits(shift as u32); // = self · 2^(2·keff), an integer
        let r = n.isqrt(); // floor(√self · 2^keff)
        let lo = Exact::new(r.clone(), -(keff as i32));
        let hi = Exact::new(&r + &BigInt::from_i64(1), -(keff as i32));
        (lo, hi)
    }

    /// Lossy `f64` view (for filters/hints/debug only).
    pub fn to_f64(&self) -> f64 {
        // m · 2^e ; use ldexp-style scaling. Clamp extreme exponents.
        let m = self.mantissa.to_f64();
        libm_ldexp(m, self.exp)
    }
}

/// `x · 2^e` using only core float ops (no libm dependency): split the exponent
/// into steps that individually stay in range.
fn libm_ldexp(mut x: f64, mut e: i32) -> f64 {
    while e > 1000 {
        x *= (1u64 << 62) as f64;
        e -= 62;
    }
    while e < -1000 {
        x *= 1.0 / (1u64 << 62) as f64;
        e += 62;
    }
    x * 2f64.powi(e)
}

impl From<i64> for Exact {
    fn from(v: i64) -> Self {
        Exact::from_i64(v)
    }
}
impl From<i32> for Exact {
    fn from(v: i32) -> Self {
        Exact::from_i64(v as i64)
    }
}
impl From<f64> for Exact {
    fn from(v: f64) -> Self {
        Exact::from_f64(v)
    }
}

impl Neg for Exact {
    type Output = Exact;
    fn neg(self) -> Exact {
        Exact { mantissa: -self.mantissa, exp: self.exp }
    }
}

macro_rules! forward_binop {
    ($trait:ident, $method:ident, $impl_method:ident) => {
        impl $trait<&Exact> for &Exact {
            type Output = Exact;
            fn $method(self, rhs: &Exact) -> Exact {
                self.$impl_method(rhs)
            }
        }
        impl $trait<Exact> for Exact {
            type Output = Exact;
            fn $method(self, rhs: Exact) -> Exact {
                self.$impl_method(&rhs)
            }
        }
        impl $trait<&Exact> for Exact {
            type Output = Exact;
            fn $method(self, rhs: &Exact) -> Exact {
                self.$impl_method(rhs)
            }
        }
        impl $trait<Exact> for &Exact {
            type Output = Exact;
            fn $method(self, rhs: Exact) -> Exact {
                self.$impl_method(&rhs)
            }
        }
    };
}

forward_binop!(Add, add, add_ref);
forward_binop!(Sub, sub, sub_ref);
forward_binop!(Mul, mul, mul_ref);

impl PartialEq for Exact {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Exact {}

impl PartialOrd for Exact {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Exact {
    /// Exact total order: align to a common exponent, compare mantissas.
    fn cmp(&self, other: &Self) -> Ordering {
        let (a, b, _e) = self.align(other);
        a.cmp(&b)
    }
}

impl core::fmt::Debug for Exact {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "Exact({:?} * 2^{})", self.mantissa, self.exp)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::SplitMix64;

    #[test]
    fn f64_roundtrip_exact_values() {
        // Values with exact f64 representations round-trip exactly through to_f64.
        for &x in &[0.0, 1.0, -1.0, 0.5, -0.25, 3.0, 1024.0, 0.125, 12345.75] {
            let e = Exact::from_f64(x);
            assert_eq!(e.to_f64(), x, "roundtrip {x}");
        }
    }

    #[test]
    fn integer_arithmetic_matches_i128() {
        let mut rng = SplitMix64::new(7);
        for _ in 0..100_000 {
            let a = rng.range_i64(-1_000_000, 1_000_000);
            let b = rng.range_i64(-1_000_000, 1_000_000);
            let ea = Exact::from_i64(a);
            let eb = Exact::from_i64(b);
            assert_eq!((&ea + &eb).to_f64(), (a + b) as f64);
            assert_eq!((&ea - &eb).to_f64(), (a - b) as f64);
            assert_eq!((&ea * &eb).to_f64(), (a * b) as f64);
            assert_eq!(ea.cmp(&eb), a.cmp(&b));
        }
    }

    #[test]
    fn f64_arithmetic_is_exact() {
        // 0.1 + 0.2 != 0.3 in f64, but as exact dyadics the sum equals the exact
        // dyadic value of the f64 (0.1)+(0.2), which is exactly the f64 0.1+0.2.
        let a = Exact::from_f64(0.1);
        let b = Exact::from_f64(0.2);
        let sum = &a + &b;
        // The exact sum of the two dyadics equals the exact dyadic of (0.1+0.2)?
        // No: 0.1+0.2 in f64 rounds. But sum (exact) should be > exact(0.3).
        let three_tenths = Exact::from_f64(0.3);
        assert_eq!(sum.cmp(&three_tenths), core::cmp::Ordering::Greater);
        // And it must equal exact(0.1) + exact(0.2) recomputed.
        assert_eq!(sum, &Exact::from_f64(0.1) + &Exact::from_f64(0.2));
    }

    #[test]
    fn products_of_f64_are_exact() {
        // (2^-10) * (2^-10) = 2^-20, exactly representable and equal to f64 product.
        let a = Exact::from_f64(2f64.powi(-10));
        let p = &a * &a;
        assert_eq!(p.to_f64(), 2f64.powi(-20));
        // A product that would round in f64 but is exact as a dyadic:
        // (1 + 2^-52) is an f64; its square is not an f64, so exact != f64 square.
        let one_plus_ulp = Exact::from_f64(1.0 + 2f64.powi(-52));
        let sq = &one_plus_ulp * &one_plus_ulp;
        // exact square = 1 + 2·2^-52 + 2^-104 ; compare to the rounded f64 square.
        let f64_sq = (1.0 + 2f64.powi(-52)) * (1.0 + 2f64.powi(-52));
        assert_eq!(sq.cmp(&Exact::from_f64(f64_sq)), core::cmp::Ordering::Greater);
    }

    #[test]
    fn normalized_is_value_preserving() {
        let mut rng = SplitMix64::new(555);
        for _ in 0..20_000 {
            let a = Exact::from_f64(rng.next_f64() * 1e6 - 5e5);
            assert_eq!(a.normalized().cmp(&a), core::cmp::Ordering::Equal);
        }
    }

    #[test]
    fn sqrt_bounds_brackets_and_tightens() {
        let mut rng = SplitMix64::new(0x5B0);
        for _ in 0..20_000 {
            let v = (rng.next_u64() % 1_000_000) as i64;
            let s = Exact::from_i64(v);
            for k in [4u32, 12, 24] {
                let (lo, hi) = s.sqrt_bounds(k);
                // lo² ≤ s ≤ hi²
                assert!((&lo * &lo).cmp(&s) != core::cmp::Ordering::Greater, "lo²≤s v={v} k={k}");
                assert!((&hi * &hi).cmp(&s) != core::cmp::Ordering::Less, "hi²≥s v={v} k={k}");
                // width ≤ 2^-k
                let width = &hi - &lo;
                assert!(width.cmp(&Exact::new(crate::int::BigInt::from_i64(1), -(k as i32) + 1))
                    != core::cmp::Ordering::Greater, "width v={v} k={k}");
            }
        }
        // Fractional dyadic radicand: √0.25 = 0.5 exactly bracketed.
        let (lo, hi) = Exact::from_f64(0.25).sqrt_bounds(20);
        assert!(lo.to_f64() <= 0.5 && 0.5 <= hi.to_f64());
    }

    #[test]
    fn sign_and_zero() {
        assert!(Exact::zero().is_zero());
        assert_eq!(Exact::from_f64(-3.5).sign(), core::cmp::Ordering::Less);
        assert_eq!(Exact::from_f64(0.0).sign(), core::cmp::Ordering::Equal);
        assert_eq!((&Exact::from_f64(1.5) - &Exact::from_f64(1.5)).sign(), core::cmp::Ordering::Equal);
    }
}
