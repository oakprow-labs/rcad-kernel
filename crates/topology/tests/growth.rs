//! That the time a check takes grows with the square of the size and not the
//! cube, measured so that a busy machine does not change the answer.

use std::time::Duration;

/// The vertices in the smaller and the larger body to time.
pub const SIZES: [usize; 2] = [250, 1000];

/// How many times longer the larger body may take. The square of the size
/// alone gives 16, and less with the parts that grow slower (about 13 in a
/// debug build); the cube gives 64.
const LIMIT: f64 = 23.0;

/// How many rounds must agree.
const MAJORITY: usize = if cfg!(debug_assertions) { 5 } else { 25 };

/// Asserts that `large`, the time for `SIZES[1]` vertices, is under `LIMIT`
/// times `small`, the time for `SIZES[0]`, in most rounds.
///
/// Each round compares one `large` with 16 `small`, half of them before it and
/// half after. Both sides then last about as long, over the same stretch of
/// time, so other work slows both alike. The fastest single runs would not do:
/// a `small` can fit in a quiet moment that is too short for any `large`.
#[track_caller]
pub fn assert_quadratic(mut small: impl FnMut() -> Duration, mut large: impl FnMut() -> Duration) {
    let mut ratios = Vec::new();
    let mut over = 0;
    while ratios.len() - over < MAJORITY {
        let mut eight = || (0..8).map(|_| small()).sum::<Duration>();
        let before = eight();
        let long = large();
        let short = (before + eight()) / 16;
        let ratio = long.as_secs_f64() / short.as_secs_f64();
        ratios.push(ratio);
        if ratio >= LIMIT {
            over += 1;
        }
        assert!(over < MAJORITY, "times longer, by round: {ratios:.1?}");
    }
}
