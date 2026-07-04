//! One-root numbers `p + q√s` — the exact number type for circular arcs.
//!
//! Circle–circle and circle–line intersection coordinates are of the form
//! `p + q√s` with `p, q, s` exact rationals (`s ≥ 0`) — a *one-root number*. The
//! two intersection points of a given pair share the same `s`, differing only in
//! the sign of `q`.
//!
//! The key operation is [`OneRoot::sign`]: it decides the sign **exactly, without
//! ever evaluating `√s`**, by squaring with sign tracking. This is what makes arc
//! predicates square-root-free.
//!
//! Arithmetic here is within a *single* extension `ℚ(√s)` (same `s`), which is
//! all that circle-pair intersection coordinates need. Comparisons across
//! *different* `s` (event ordering between different circle pairs) are handled
//! separately by [`compare_cross`].

use crate::exact::Exact;
use core::cmp::Ordering;

/// An exact value `p + q·√s`, with `s ≥ 0`.
#[derive(Clone, Debug)]
pub struct OneRoot {
    pub p: Exact,
    pub q: Exact,
    /// The (non-negative) radicand. When `q == 0` this is irrelevant.
    pub s: Exact,
}

impl OneRoot {
    /// A pure rational value (`q = 0`).
    pub fn rational(p: Exact) -> Self {
        OneRoot { p, q: Exact::zero(), s: Exact::zero() }
    }

    /// `p + q·√s`. `s` must be ≥ 0.
    pub fn new(p: Exact, q: Exact, s: Exact) -> Self {
        debug_assert!(s.sign() != Ordering::Less, "radicand must be non-negative");
        OneRoot { p, q, s }
    }

    /// The exact sign of the value, computed without evaluating `√s`.
    pub fn sign(&self) -> Ordering {
        // p + q√s.
        if self.q.sign() == Ordering::Equal || self.s.sign() == Ordering::Equal {
            return self.p.sign();
        }
        let a = self.p.sign(); // sign of the rational part
        let b = self.q.sign(); // sign of q√s (√s > 0 here)
        if a == Ordering::Equal {
            return b;
        }
        if a == b {
            return a;
        }
        // Opposite signs: compare |p| vs |q|√s by squaring → p² vs q²·s.
        let p2 = &self.p * &self.p;
        let q2s = &(&self.q * &self.q) * &self.s;
        let c = p2.cmp(&q2s);
        if a == Ordering::Greater {
            c
        } else {
            c.reverse()
        }
    }

    /// Is this exactly zero?
    pub fn is_zero(&self) -> bool {
        self.sign() == Ordering::Equal
    }

    /// Negate.
    pub fn neg(&self) -> OneRoot {
        OneRoot { p: -self.p.clone(), q: -self.q.clone(), s: self.s.clone() }
    }

    /// Add two values in the **same** extension `ℚ(√s)`.
    pub fn add(&self, o: &OneRoot) -> OneRoot {
        debug_assert!(self.same_ext(o));
        OneRoot {
            p: &self.p + &o.p,
            q: &self.q + &o.q,
            s: self.pick_s(o),
        }
    }

    /// Subtract two values in the same extension.
    pub fn sub(&self, o: &OneRoot) -> OneRoot {
        debug_assert!(self.same_ext(o));
        OneRoot {
            p: &self.p - &o.p,
            q: &self.q - &o.q,
            s: self.pick_s(o),
        }
    }

    /// Multiply two values in the same extension:
    /// `(p₁+q₁√s)(p₂+q₂√s) = (p₁p₂ + q₁q₂ s) + (p₁q₂ + q₁p₂)√s`.
    pub fn mul(&self, o: &OneRoot) -> OneRoot {
        debug_assert!(self.same_ext(o));
        let s = self.pick_s(o);
        let p = &(&self.p * &o.p) + &(&(&self.q * &o.q) * &s);
        let q = &(&self.p * &o.q) + &(&self.q * &o.p);
        OneRoot { p, q, s }
    }

    /// Compare two values in the same extension. (Not `Ord`: the order is only
    /// defined within a single extension `ℚ(√s)`; use [`compare_cross`] across
    /// different `s`.)
    pub fn compare(&self, o: &OneRoot) -> Ordering {
        self.sub(o).sign()
    }

    /// Do the two operands live in a compatible extension (same `s`, or at least
    /// one is purely rational)?
    fn same_ext(&self, o: &OneRoot) -> bool {
        self.q.sign() == Ordering::Equal
            || o.q.sign() == Ordering::Equal
            || self.s == o.s
    }

    /// The radicand to keep after a same-extension operation (the non-trivial one).
    fn pick_s(&self, o: &OneRoot) -> Exact {
        if self.q.sign() != Ordering::Equal {
            self.s.clone()
        } else {
            o.s.clone()
        }
    }

    /// Lossy `f64` value (for hints/debug/tests only).
    pub fn to_f64(&self) -> f64 {
        self.p.to_f64() + self.q.to_f64() * self.s.to_f64().max(0.0).sqrt()
    }
}

/// Exact sign of `p + m·√s1 − n·√s2` (comparison across two possibly-different
/// extensions), computed by isolating and squaring twice — no `√`.
///
/// Used to order events / compare coordinates coming from *different* circle
/// pairs. `s1, s2 ≥ 0`.
pub fn compare_cross(p: &Exact, m: &Exact, s1: &Exact, n: &Exact, s2: &Exact) -> Ordering {
    // Reduce to sign of  A + B√s2  where A = p + m√s1 is itself a one-root number.
    // sign(A − n√s2): treat as OneRoot{ p:?, q:−n, s:s2 } but with rational part A
    // that carries √s1. We evaluate by two squarings.
    //
    // Step 1: X := p + m√s1  (OneRoot in s1).  We want sign(X − n√s2).
    // If n == 0: just sign(X).
    let x = OneRoot::new(p.clone(), m.clone(), s1.clone());
    if n.sign() == Ordering::Equal {
        return x.sign();
    }
    if m.sign() == Ordering::Equal {
        // X is rational p; compare p vs n√s2 directly.
        return OneRoot::new(p.clone(), -n.clone(), s2.clone()).sign();
    }
    // General case: sign(X − n√s2) where X = p + m√s1.
    // Move: X ⋛ n√s2. Let sx = sign(X), sn = sign(n) (sign of n√s2, since √s2≥0).
    let sx = x.sign();
    let sn = n.sign();
    if sx != sn {
        // X and n√s2 have different signs (or one is zero): sign is sign(X) if
        // they differ, decided directly.
        return if sx == Ordering::Equal { sn.reverse() } else { sx };
    }
    if sx == Ordering::Equal {
        // both zero
        return Ordering::Equal;
    }
    // Same nonzero sign: compare magnitudes by squaring. |X|² vs n²·s2.
    // X² = (p + m√s1)² = p² + m²s1 + 2pm√s1  → a one-root number in s1.
    let x2 = x.mul(&x); // (p² + m² s1) + (2 p m)√s1
    let n2s2 = OneRoot::rational(&(n * n) * s2);
    // Compare X² vs n²s2: sign(X² − n²s2), a one-root sign in s1.
    let cmp_sq = x2.sub(&n2s2).sign();
    // If X, n√s2 both positive: X > n√s2 ⟺ X² > n²s2.
    // If both negative: X > n√s2 ⟺ |X| < |n√s2| ⟺ X² < n²s2 ⟺ reverse.
    if sx == Ordering::Greater {
        cmp_sq
    } else {
        cmp_sq.reverse()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::SplitMix64;

    fn e(v: i64) -> Exact {
        Exact::from_i64(v)
    }

    #[test]
    fn sign_matches_float_random() {
        // For random small rationals, the exact sign must match the (safe) float
        // evaluation whenever the float value is comfortably away from zero.
        let mut rng = SplitMix64::new(0x1234);
        for _ in 0..500_000 {
            let p = rng.range_i64(-50, 50);
            let q = rng.range_i64(-50, 50);
            let s = rng.range_i64(0, 50);
            let val = OneRoot::new(e(p), e(q), e(s));
            let fv = p as f64 + q as f64 * (s as f64).sqrt();
            if fv.abs() > 1e-6 {
                let want = if fv > 0.0 { Ordering::Greater } else { Ordering::Less };
                assert_eq!(val.sign(), want, "p={p} q={q} s={s} fv={fv}");
            }
        }
    }

    #[test]
    fn sign_exact_boundaries() {
        // 1 - √1 = 0.
        assert_eq!(OneRoot::new(e(1), e(-1), e(1)).sign(), Ordering::Equal);
        // 2 - √3: 2 > 1.732 → positive.
        assert_eq!(OneRoot::new(e(2), e(-1), e(3)).sign(), Ordering::Greater);
        // 1 - √3 → negative.
        assert_eq!(OneRoot::new(e(1), e(-1), e(3)).sign(), Ordering::Less);
        // 5 - 3√3 = 5 - 5.196 → negative.
        assert_eq!(OneRoot::new(e(5), e(-3), e(3)).sign(), Ordering::Less);
        // 3√3 - 5 → positive (reverse of above).
        assert_eq!(OneRoot::new(e(-5), e(3), e(3)).sign(), Ordering::Greater);
        // Exactly on: √4 = 2 so 2 - √4 = 0.
        assert_eq!(OneRoot::new(e(2), e(-1), e(4)).sign(), Ordering::Equal);
        // pure rational and pure radical.
        assert_eq!(OneRoot::rational(e(-7)).sign(), Ordering::Less);
        assert_eq!(OneRoot::new(e(0), e(2), e(5)).sign(), Ordering::Greater);
    }

    #[test]
    fn arithmetic_same_extension() {
        // (1 + √2) + (2 - √2) = 3.
        let a = OneRoot::new(e(1), e(1), e(2));
        let b = OneRoot::new(e(2), e(-1), e(2));
        assert_eq!(a.add(&b).compare(&OneRoot::rational(e(3))), Ordering::Equal);
        // (1 + √2)·(1 - √2) = 1 - 2 = -1.
        let c = OneRoot::new(e(1), e(-1), e(2));
        assert_eq!(a.mul(&c).compare(&OneRoot::rational(e(-1))), Ordering::Equal);
        // (1+√2)² = 3 + 2√2.
        let sq = a.mul(&a);
        assert_eq!(sq.compare(&OneRoot::new(e(3), e(2), e(2))), Ordering::Equal);
    }

    #[test]
    fn cross_extension_compare() {
        // Compare √2 vs √3: p=0, m=1, s1=2, n=1, s2=3 → 0 + √2 − √3 < 0.
        assert_eq!(compare_cross(&e(0), &e(1), &e(2), &e(1), &e(3)), Ordering::Less);
        // √3 vs √2 → positive.
        assert_eq!(compare_cross(&e(0), &e(1), &e(3), &e(1), &e(2)), Ordering::Greater);
        // 1 + √2 vs √3: 2.414 vs 1.732 → positive.
        assert_eq!(compare_cross(&e(1), &e(1), &e(2), &e(1), &e(3)), Ordering::Greater);
        // √2 vs √2 (same value) → equal.
        assert_eq!(compare_cross(&e(0), &e(1), &e(2), &e(1), &e(2)), Ordering::Equal);
        // 3 + 2√2 (=5.828) vs 4√3 (=6.928) → negative.
        assert_eq!(compare_cross(&e(3), &e(2), &e(2), &e(4), &e(3)), Ordering::Less);
    }

    #[test]
    fn cross_extension_matches_float_random() {
        let mut rng = SplitMix64::new(0x99);
        for _ in 0..200_000 {
            let p = rng.range_i64(-20, 20);
            let m = rng.range_i64(-20, 20);
            let s1 = rng.range_i64(0, 30);
            let n = rng.range_i64(-20, 20);
            let s2 = rng.range_i64(0, 30);
            let fv = p as f64 + m as f64 * (s1 as f64).sqrt() - n as f64 * (s2 as f64).sqrt();
            if fv.abs() > 1e-6 {
                let want = if fv > 0.0 { Ordering::Greater } else { Ordering::Less };
                assert_eq!(
                    compare_cross(&e(p), &e(m), &e(s1), &e(n), &e(s2)),
                    want,
                    "p={p} m={m} s1={s1} n={n} s2={s2} fv={fv}"
                );
            }
        }
    }
}
