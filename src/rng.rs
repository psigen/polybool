//! Tiny deterministic PRNG for tests, benches, and the differential fuzz loop.
//!
//! In-house so the library and its test harness pull **zero** external
//! dependencies (no `rand`, no `proptest`). This is SplitMix64 — small, fast,
//! and statistically good enough for generating geometric test corpora. It is
//! NOT cryptographic and must not be used for anything security-sensitive.

/// SplitMix64 generator. Seed it explicitly so every test run is reproducible.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    /// Create a generator from an explicit seed.
    pub fn new(seed: u64) -> Self {
        SplitMix64 { state: seed }
    }

    /// Next raw 64-bit value.
    pub fn next_u64(&mut self) -> u64 {
        // Reference SplitMix64 constants (Vigna).
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform `f64` in `[0, 1)` (53-bit mantissa).
    pub fn next_f64(&mut self) -> f64 {
        // Top 53 bits → [0,1).
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Uniform integer in `[lo, hi]` (inclusive). Requires `lo <= hi`.
    pub fn range_i64(&mut self, lo: i64, hi: i64) -> i64 {
        debug_assert!(lo <= hi);
        let span = (hi as i128 - lo as i128 + 1) as u128;
        let r = (self.next_u64() as u128) % span;
        (lo as i128 + r as i128) as i64
    }
}

/// Run a (test) body with a hard wall-clock deadline: fails fast with a clear
/// panic if it overruns, instead of pegging the CPU indefinitely. Use it to wrap
/// heavy property/fuzz tests so a future runaway (e.g. an unbounded refinement
/// loop) is reported in seconds rather than hanging. Zero-dependency (std only).
///
/// A panic inside `f` is propagated faithfully. If `f` overruns, its worker
/// thread is abandoned (it stops when the test process exits — pair with an
/// external `timeout` for a hard process kill; see `tools/test.sh`).
pub fn deadline<F>(secs: u64, f: F)
where
    F: FnOnce() + Send + 'static,
{
    use std::sync::mpsc::{channel, RecvTimeoutError};
    use std::time::Duration;
    let (tx, rx) = channel::<()>();
    let handle = std::thread::spawn(move || {
        f();
        let _ = tx.send(());
    });
    match rx.recv_timeout(Duration::from_secs(secs)) {
        Ok(()) => handle.join().expect("test body panicked"),
        // Sender dropped without sending ⇒ f panicked; join re-raises it.
        Err(RecvTimeoutError::Disconnected) => {
            handle.join().expect("test body panicked");
        }
        Err(RecvTimeoutError::Timeout) => {
            panic!("test exceeded {secs}s deadline — likely a hang or runaway loop");
        }
    }
}
