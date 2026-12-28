//! Times `orient2d` and `orient3d` on four kinds of input, so the exact
//! stages can be compared by measurement. Run in release:
//!
//! ```text
//! cargo run --release -p rcad-numeric --example orient_bench
//! ```
//!
//! - **general**: random points, which the f64 filter settles;
//! - **on a face**: points exactly on axis-aligned box faces, with coordinates
//!   on a 1/64 mm grid, as CAD bodies have; every answer is zero, so every
//!   call misses the filter;
//! - **near**: points on a tilted plane, written as decimals in millimetres
//!   at offsets up to 1e4 mm, so rounding leaves them a few ulps off it;
//! - **extreme**: magnitudes outside 2^±300, which skip the filter.

use rcad_numeric::{Sign, orient2d, orient3d};
use std::hint::black_box;
use std::time::Instant;

/// SplitMix64, seeded, so every run times the same inputs.
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `[-1, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

const N: usize = 20_000;
const ROUNDS: usize = 25;

fn time<T: Copy>(name: &str, cases: &[T], f: impl Fn(T) -> Option<Sign>) {
    let mut zeros = 0;
    for &c in cases {
        zeros += usize::from(f(c) == Some(Sign::Zero));
    }
    let mut best = f64::INFINITY;
    for _ in 0..ROUNDS {
        let start = Instant::now();
        for &c in cases {
            black_box(f(black_box(c)));
        }
        best = best.min(start.elapsed().as_secs_f64());
    }
    let ns = best * 1e9 / cases.len() as f64;
    let zero_share = 100.0 * zeros as f64 / cases.len() as f64;
    println!("{name:<20} {ns:>9.1} ns/call   {zero_share:>5.1}% zero");
}

fn main() {
    let mut rng = Seeded(7);
    let mut p2 = |scale: f64| [rng.unit() * scale, rng.unit() * scale];
    let general2: Vec<_> = (0..N).map(|_| (p2(100.0), p2(100.0), p2(100.0))).collect();
    let mut rng = Seeded(8);
    let mut p3 = |scale: f64| [rng.unit() * scale, rng.unit() * scale, rng.unit() * scale];
    let general3: Vec<_> = (0..N)
        .map(|_| (p3(100.0), p3(100.0), p3(100.0), p3(100.0)))
        .collect();

    // On a face: a box face z = h, or a box edge y = h in 2D, on a 1/64 grid.
    let mut rng = Seeded(9);
    let mut grid = || ((rng.unit() * 64_000.0).round()) / 64.0;
    let face3: Vec<_> = (0..N)
        .map(|_| {
            let h = grid();
            let mut q = || [grid(), grid(), h];
            (q(), q(), q(), q())
        })
        .collect();
    let face2: Vec<_> = (0..N)
        .map(|_| {
            let h = grid();
            let mut q = || [grid(), h];
            (q(), q(), q())
        })
        .collect();

    // Near: the plane z = 0.3x + 0.7y + 12.5 at offsets up to 1e4 mm, and
    // the line y = 0.3x + 12.5, with points rounded to f64.
    let mut rng = Seeded(10);
    let near3: Vec<_> = (0..N)
        .map(|_| {
            let offset = rng.unit() * 1e4;
            let mut q = || {
                let (x, y) = (offset + rng.unit() * 50.0, offset + rng.unit() * 50.0);
                [x, y, 0.3 * x + 0.7 * y + 12.5]
            };
            (q(), q(), q(), q())
        })
        .collect();
    let near2: Vec<_> = (0..N)
        .map(|_| {
            let offset = rng.unit() * 1e4;
            let mut q = || {
                let x = offset + rng.unit() * 50.0;
                [x, 0.3 * x + 12.5]
            };
            (q(), q(), q())
        })
        .collect();

    // Extreme: a sliver from 1 to 1e300, outside the filter's range.
    let mut rng = Seeded(11);
    let extreme3: Vec<_> = (0..N)
        .map(|_| {
            let big = 1e300 * (1.0 + rng.unit().abs());
            (
                [-big, 0.0, 0.0],
                [0.0, rng.unit(), 0.0],
                [0.0, 0.0, rng.unit()],
                [big, 0.0, 0.0],
            )
        })
        .collect();
    let extreme2: Vec<_> = (0..N)
        .map(|_| {
            let big = 1e300 * (1.0 + rng.unit().abs());
            ([-big, rng.unit()], [big, rng.unit()], [0.0, rng.unit()])
        })
        .collect();

    println!("orient2d");
    time("  general", &general2, |(a, b, c)| orient2d(a, b, c));
    time("  on a face", &face2, |(a, b, c)| orient2d(a, b, c));
    time("  near", &near2, |(a, b, c)| orient2d(a, b, c));
    time("  extreme", &extreme2, |(a, b, c)| orient2d(a, b, c));
    println!("orient3d");
    time("  general", &general3, |(a, b, c, d)| orient3d(a, b, c, d));
    time("  on a face", &face3, |(a, b, c, d)| orient3d(a, b, c, d));
    time("  near", &near3, |(a, b, c, d)| orient3d(a, b, c, d));
    time("  extreme", &extreme3, |(a, b, c, d)| orient3d(a, b, c, d));
}
