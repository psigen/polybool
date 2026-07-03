//! Conservative floating-point interval arithmetic — the predicate *filter*.
//!
//! Every predicate is first evaluated in intervals. If the resulting interval
//! excludes zero, its sign is certain and we return it at ~float speed. Only
//! when the interval straddles zero do we fall back to exact [`Exact`] evaluation.
//!
//! **Correctness rule:** the interval must *always* contain the true real value.
//! We guarantee this without touching FPU rounding modes (which `std` does not
//! expose) by computing each bound with round-to-nearest and then widening it
//! one ULP outward (`next_down` for lower, `next_up` for upper). A single
//! round-to-nearest op errs by < ½ ULP, so a full-ULP outward nudge is a safe
//! over-approximation. This is the single most correctness-critical component in
//! the crate, so it is deliberately loose (never tight-but-wrong) and is
//! cross-checked against [`Exact`] over millions of inputs in the tests.
//!
//! [`Exact`]: crate::exact::Exact

use core::cmp::Ordering;

/// A closed floating-point interval `[lo, hi]` guaranteed to contain the true value.
#[derive(Clone, Copy, Debug)]
pub struct Interval {
    pub lo: f64,
    pub hi: f64,
}

impl Interval {
    /// Exact point interval `[x, x]`. Sound because every `f64` coordinate is
    /// exactly itself; no widening needed for a leaf value.
    pub fn point(x: f64) -> Self {
        debug_assert!(x.is_finite());
        Interval { lo: x, hi: x }
    }

    /// Widen `[lo, hi]` one ULP outward to absorb the rounding of the op that
    /// produced it.
    fn widen(lo: f64, hi: f64) -> Self {
        Interval { lo: lo.next_down(), hi: hi.next_up() }
    }

    /// The certain sign of the value, or `None` if the interval straddles zero.
    pub fn certain_sign(&self) -> Option<Ordering> {
        if self.lo > 0.0 {
            Some(Ordering::Greater)
        } else if self.hi < 0.0 {
            Some(Ordering::Less)
        } else if self.lo == 0.0 && self.hi == 0.0 {
            Some(Ordering::Equal)
        } else {
            None
        }
    }

}

impl core::ops::Add for Interval {
    type Output = Interval;
    fn add(self, o: Interval) -> Interval {
        Interval::widen(self.lo + o.lo, self.hi + o.hi)
    }
}
impl core::ops::Sub for Interval {
    type Output = Interval;
    fn sub(self, o: Interval) -> Interval {
        Interval::widen(self.lo - o.hi, self.hi - o.lo)
    }
}
impl core::ops::Mul for Interval {
    type Output = Interval;
    /// Sign-agnostic product: min/max of the four corner products, widened.
    fn mul(self, o: Interval) -> Interval {
        let p1 = self.lo * o.lo;
        let p2 = self.lo * o.hi;
        let p3 = self.hi * o.lo;
        let p4 = self.hi * o.hi;
        let lo = p1.min(p2).min(p3).min(p4);
        let hi = p1.max(p2).max(p3).max(p4);
        Interval::widen(lo, hi)
    }
}
impl core::ops::Neg for Interval {
    type Output = Interval;
    fn neg(self) -> Interval {
        Interval { lo: -self.hi, hi: -self.lo }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::Exact;
    use crate::rng::SplitMix64;
    use core::cmp::Ordering;

    /// The core soundness property: for a random arithmetic expression over f64
    /// leaves, the interval result must CONTAIN the exact result, and whenever
    /// the interval reports a certain sign, that sign must equal the exact sign.
    #[test]
    fn interval_contains_exact_and_signs_agree() {
        let mut rng = SplitMix64::new(0xABCDEF);
        for _ in 0..1_000_000 {
            // Build a small random expression: (a*b) - (c*d) + e  (orient2d-shaped).
            let a = rng.next_f64() * 2000.0 - 1000.0;
            let b = rng.next_f64() * 2000.0 - 1000.0;
            let c = rng.next_f64() * 2000.0 - 1000.0;
            let d = rng.next_f64() * 2000.0 - 1000.0;
            let e = rng.next_f64() * 2000.0 - 1000.0;

            // Interval evaluation.
            let (ia, ib, ic, id, ie) = (
                Interval::point(a),
                Interval::point(b),
                Interval::point(c),
                Interval::point(d),
                Interval::point(e),
            );
            let iv = (ia * ib) - (ic * id) + ie;

            // Exact evaluation.
            let (xa, xb, xc, xd, xe) = (
                Exact::from_f64(a),
                Exact::from_f64(b),
                Exact::from_f64(c),
                Exact::from_f64(d),
                Exact::from_f64(e),
            );
            let xv = &(&(&xa * &xb) - &(&xc * &xd)) + &xe;

            // Containment: lo <= exact <= hi.
            let lo = Exact::from_f64(iv.lo);
            let hi = Exact::from_f64(iv.hi);
            assert!(
                lo.cmp(&xv) != Ordering::Greater,
                "lower bound {} exceeded exact value",
                iv.lo
            );
            assert!(
                hi.cmp(&xv) != Ordering::Less,
                "upper bound {} below exact value",
                iv.hi
            );

            // Sign agreement when the filter is certain.
            if let Some(s) = iv.certain_sign() {
                assert_eq!(s, xv.sign(), "filter certain-sign disagreed with exact");
            }
        }
    }

    #[test]
    fn certain_sign_basic() {
        assert_eq!(Interval::point(1.0).certain_sign(), Some(Ordering::Greater));
        assert_eq!(Interval::point(-1.0).certain_sign(), Some(Ordering::Less));
        assert_eq!(Interval::point(0.0).certain_sign(), Some(Ordering::Equal));
        // A straddling interval is uncertain.
        let straddle = Interval { lo: -1.0, hi: 1.0 };
        assert_eq!(straddle.certain_sign(), None);
    }
}
