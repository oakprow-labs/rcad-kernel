//! Behavioural tests for the orientation predicates.
//!
//! The predicates are exact: the sign of the true determinant of the given
//! coordinates, for every finite input. `None` only for a NaN or an infinity.
//! Task 14b's corpus, in `degenerate.rs`, holds the cases plain `f64` got
//! wrong; the seeded sweeps here compare against determinants computed in
//! integers.

use rcad_numeric::{Sign, orient2d, orient3d};

/// 2^-53: one unit in the last place of numbers in `[0.5, 1)`.
const ULP_HALF: f64 = f64::EPSILON / 2.0;

fn flip(sign: Sign) -> Sign {
    match sign {
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
        Sign::Positive => Sign::Negative,
    }
}

// orient2d

#[test]
fn anticlockwise_is_positive_and_clockwise_negative() {
    let (a, b, c) = ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
    assert_eq!(orient2d(a, b, c), Some(Sign::Positive));
    assert_eq!(orient2d(a, c, b), Some(Sign::Negative));
}

#[test]
fn collinear_and_repeated_points_are_zero() {
    let (a, b, c) = ([0.0, 0.0], [1.0, 1.0], [2.0, 2.0]);
    assert_eq!(orient2d(a, b, c), Some(Sign::Zero));
    assert_eq!(orient2d(c, a, b), Some(Sign::Zero));
    assert_eq!(orient2d(a, a, b), Some(Sign::Zero));
    assert_eq!(orient2d(a, a, a), Some(Sign::Zero));
}

// Swapping two points reverses the turn; rotating all three keeps it.
#[test]
fn orient2d_is_antisymmetric_and_cyclic() {
    let triples = [
        ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]),
        ([3.0, -2.0], [-1.0, 5.0], [0.5, 0.25]),
        ([0.0, 0.0], [1.0, 1.0], [2.0, 2.0]),
        ([-7.0, 1.0], [2.0, 3.0], [4.0, -6.0]),
    ];
    for (a, b, c) in triples {
        let sign = orient2d(a, b, c).unwrap();
        assert_eq!(orient2d(b, c, a), Some(sign));
        assert_eq!(orient2d(c, a, b), Some(sign));
        assert_eq!(orient2d(b, a, c), Some(flip(sign)));
        assert_eq!(orient2d(a, c, b), Some(flip(sign)));
        assert_eq!(orient2d(c, b, a), Some(flip(sign)));
    }
}

// Moving every point by the same amount changes nothing, here where the
// moved coordinates are exact.
#[test]
fn orient2d_ignores_an_exact_translation() {
    let (a, b, c) = ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
    for shift in [1024.0, -1.0e6, 2.0f64.powi(40)] {
        let moved = |p: [f64; 2]| [p[0] + shift, p[1] - shift];
        assert_eq!(orient2d(moved(a), moved(b), moved(c)), Some(Sign::Positive));
    }
}

// The line y = x through (0, 0) and (1, 1), and points on it and one unit in
// the last place off it either way. Every step of these is exact, so the
// sign is right: zero exactly on the line, and not zero one ulp off.
#[test]
fn one_ulp_off_a_line_is_not_on_it() {
    let (a, b) = ([0.0, 0.0], [1.0, 1.0]);
    assert_eq!(orient2d(a, b, [0.5, 0.5]), Some(Sign::Zero));
    assert_eq!(orient2d(a, b, [0.5, 0.5 + ULP_HALF]), Some(Sign::Positive));
    assert_eq!(orient2d(a, b, [0.5 + ULP_HALF, 0.5]), Some(Sign::Negative));
}

#[test]
fn orient2d_has_no_answer_for_non_finite_input() {
    let (a, b) = ([0.0, 0.0], [1.0, 0.0]);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(orient2d(a, b, [bad, 1.0]), None);
        assert_eq!(orient2d([0.0, bad], b, [0.0, 1.0]), None);
    }
}

// The answer does not depend on the size of the triangle: the same right
// triangle from the largest scale to the smallest subnormal, where the
// determinant itself would overflow or underflow. Scaling every point by a
// power of two never changes the true sign.
#[test]
fn orient2d_answers_at_every_scale() {
    for scale in [1e300, 1e200, 1e150, 1.0, 1e-150, 1e-200, 1e-300, 5e-324] {
        let (a, b, c) = ([0.0, 0.0], [scale, 0.0], [0.0, scale]);
        assert_eq!(orient2d(a, b, c), Some(Sign::Positive), "{scale}");
        assert_eq!(orient2d(a, c, b), Some(Sign::Negative), "{scale}");
        assert_eq!(
            orient2d(a, b, [2.0 * scale, 0.0]),
            Some(Sign::Zero),
            "{scale}"
        );
    }
}

// A difference too large for an f64 still has an answer: the sign comes
// from the coordinates, not from differences rounded in f64.
#[test]
fn orient2d_answers_when_a_difference_overflows() {
    let (half, max) = (f64::MAX / 2.0, f64::MAX);
    let top = [0.0, half];
    // a - c is -MAX, or -2 * MAX: clockwise either way.
    assert_eq!(
        orient2d([-half, 0.0], top, [half, 0.0]),
        Some(Sign::Negative)
    );
    assert_eq!(orient2d([-max, 0.0], top, [max, 0.0]), Some(Sign::Negative));
    assert_eq!(
        orient2d([-max, 0.0], [max, 0.0], [0.0, 0.0]),
        Some(Sign::Zero)
    );
}

// The line from (0, 0) to (MAX, 0) spans the whole range, and the smallest
// subnormal above or below it is not on it. The determinant is
// MAX * 2^-1074 either way, far below what plain f64 can resolve against
// terms near MAX * MAX.
#[test]
fn one_subnormal_off_a_line_across_the_whole_range_is_off_it() {
    let tiny = f64::from_bits(1);
    let (a, b) = ([0.0, 0.0], [f64::MAX, 0.0]);
    for x in [-f64::MAX, -1.0, 0.0, 3.5, f64::MAX / 3.0, f64::MAX] {
        assert_eq!(orient2d(a, b, [x, tiny]), Some(Sign::Positive), "{x}");
        assert_eq!(orient2d(a, b, [x, 0.0]), Some(Sign::Zero), "{x}");
        assert_eq!(orient2d(a, b, [x, -tiny]), Some(Sign::Negative), "{x}");
    }
}

// orient3d

// Positive when `d` is on the side of the plane of `a`, `b` and `c` from
// which they turn anticlockwise: the side (b - a) × (c - a) points to.
#[test]
fn above_is_positive_and_below_negative() {
    let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    assert_eq!(orient3d(a, b, c, [0.0, 0.0, 1.0]), Some(Sign::Positive));
    assert_eq!(orient3d(a, b, c, [0.3, 0.2, -1.0]), Some(Sign::Negative));
    assert_eq!(orient3d(a, c, b, [0.0, 0.0, 1.0]), Some(Sign::Negative));
}

#[test]
fn coplanar_and_repeated_points_are_zero() {
    let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]);
    assert_eq!(orient3d(a, b, c, [2.0, 3.0, 5.0]), Some(Sign::Zero));
    assert_eq!(orient3d(a, b, c, a), Some(Sign::Zero));
    // Three collinear points span no plane.
    let on_a_line = [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]];
    let [p, q, r] = on_a_line;
    assert_eq!(orient3d(p, q, r, [5.0, -1.0, 0.0]), Some(Sign::Zero));
}

// Swapping any two of the four points flips the sign.
#[test]
fn orient3d_flips_with_every_swap() {
    let quads = [
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        [
            [3.0, -2.0, 1.0],
            [-1.0, 5.0, 2.0],
            [0.5, 0.25, -4.0],
            [7.0, 7.0, 7.0],
        ],
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.0, 3.0, 5.0],
        ],
    ];
    for points in quads {
        let sign = orient3d(points[0], points[1], points[2], points[3]).unwrap();
        for i in 0..4 {
            for j in i + 1..4 {
                let mut swapped = points;
                swapped.swap(i, j);
                let [a, b, c, d] = swapped;
                assert_eq!(orient3d(a, b, c, d), Some(flip(sign)), "swap {i} {j}");
            }
        }
    }
}

#[test]
fn orient3d_ignores_an_exact_translation() {
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    for shift in [1024.0, -1.0e6, 2.0f64.powi(40)] {
        let [a, b, c, d] = points.map(|p| [p[0] + shift, p[1] - shift, p[2] + shift]);
        assert_eq!(orient3d(a, b, c, d), Some(Sign::Positive));
    }
}

// The tilted plane z = x + y, and points on it and one unit in the last
// place above and below it. Every step of these is exact.
#[test]
fn one_ulp_off_a_plane_is_not_on_it() {
    let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]);
    let point = |z| [0.5, 0.25, z];
    assert_eq!(orient3d(a, b, c, point(0.75)), Some(Sign::Zero));
    assert_eq!(
        orient3d(a, b, c, point(0.75 + ULP_HALF)),
        Some(Sign::Positive)
    );
    assert_eq!(
        orient3d(a, b, c, point(0.75 - ULP_HALF)),
        Some(Sign::Negative)
    );
}

#[test]
fn orient3d_has_no_answer_for_non_finite_input() {
    let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(orient3d(a, b, c, [0.0, 0.0, bad]), None);
        assert_eq!(orient3d([bad, 0.0, 0.0], b, c, [0.0, 0.0, 1.0]), None);
    }
}

#[test]
fn orient3d_answers_at_every_scale() {
    for scale in [1e300, 1e110, 1.0, 1e-110, 1e-200, 1e-300, 5e-324] {
        let z = [0.0, 0.0, 0.0];
        let (a, b, c) = ([scale, 0.0, 0.0], [0.0, scale, 0.0], [0.0, 0.0, scale]);
        assert_eq!(orient3d(z, a, b, c), Some(Sign::Positive), "{scale}");
        assert_eq!(orient3d(z, b, a, c), Some(Sign::Negative), "{scale}");
        let level = [scale, scale, 0.0];
        assert_eq!(orient3d(z, a, b, level), Some(Sign::Zero), "{scale}");
    }
}

#[test]
fn orient3d_answers_when_a_difference_overflows() {
    let (half, max) = (f64::MAX / 2.0, f64::MAX);
    let (b, c) = ([0.0, half, 0.0], [0.0, 0.0, half]);
    // (b - a) × (c - a) has a positive x, and d - a is (MAX, 0, 0) or
    // (2 * MAX, 0, 0).
    let answer = orient3d([-half, 0.0, 0.0], b, c, [half, 0.0, 0.0]);
    assert_eq!(answer, Some(Sign::Positive));
    let answer = orient3d([-max, 0.0, 0.0], b, c, [max, 0.0, 0.0]);
    assert_eq!(answer, Some(Sign::Positive));
}

// A sliver whose differences span from 1 to MAX. It is exactly positive;
// rescaled f64 read it as flat.
#[test]
fn a_sliver_spanning_the_whole_range_is_not_flat() {
    let half = f64::MAX / 2.0;
    let (b, c) = ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let answer = orient3d([-half, 0.0, 0.0], b, c, [half, 0.0, 0.0]);
    assert_eq!(answer, Some(Sign::Positive));
}

// The plane z = 0 through points as far apart as an f64 allows, and the
// smallest subnormal above and below it.
#[test]
fn one_subnormal_off_a_plane_across_the_whole_range_is_off_it() {
    let (tiny, max) = (f64::from_bits(1), f64::MAX);
    let (a, b, c) = ([-max, -max, 0.0], [max, -max, 0.0], [0.0, max, 0.0]);
    for [x, y] in [[0.0, 0.0], [max, max], [-1.0, 2.5], [-max, max]] {
        assert_eq!(orient3d(a, b, c, [x, y, tiny]), Some(Sign::Positive));
        assert_eq!(orient3d(a, b, c, [x, y, 0.0]), Some(Sign::Zero));
        assert_eq!(orient3d(a, b, c, [x, y, -tiny]), Some(Sign::Negative));
    }
}

// Seeded sweeps against an independent answer.
//
// Points with small integer coordinates have determinants that fit in an
// i128, so their exact sign is easy to compute here. Drawing coordinates
// from a narrow range makes many of them exactly collinear or coplanar.
// Building the last point on the others' line or plane with large
// multipliers, then nudging it by at most 1, makes the determinant tiny
// next to its terms, which plain f64 gets wrong. Each case is then moved into every part
// of the range, by scaling every coordinate by the same power of two (which
// keeps the sign and, for these integers, is exact), and by adding an
// offset large next to the points (exact too, for these integers and
// offsets), so the differences lose nothing but the f64 products do.

/// A small seeded generator (SplitMix64), so every failure repeats.
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// An integer in `[-bound, bound]`.
    fn int(&mut self, bound: i64) -> i64 {
        (self.next() % (2 * bound as u64 + 1)) as i64 - bound
    }
}

fn sign_of(value: i128) -> Sign {
    match value.signum() {
        -1 => Sign::Negative,
        0 => Sign::Zero,
        _ => Sign::Positive,
    }
}

fn det2(a: [i64; 2], b: [i64; 2], c: [i64; 2]) -> Sign {
    let d = |p: [i64; 2], i: usize| i128::from(p[i] - c[i]);
    sign_of(d(a, 0) * d(b, 1) - d(a, 1) * d(b, 0))
}

fn det3(a: [i64; 3], b: [i64; 3], c: [i64; 3], d: [i64; 3]) -> Sign {
    let m = |p: [i64; 3], i: usize| i128::from(p[i] - d[i]);
    let det = m(a, 0) * (m(b, 1) * m(c, 2) - m(b, 2) * m(c, 1))
        + m(b, 0) * (m(c, 1) * m(a, 2) - m(c, 2) * m(a, 1))
        + m(c, 0) * (m(a, 1) * m(b, 2) - m(a, 2) * m(b, 1));
    flip(sign_of(det))
}

/// Powers of two that keep integers up to 2^20 exact: from the subnormals
/// up to near the largest f64.
const SCALES: [i32; 8] = [-1074, -1000, -500, -60, 0, 60, 500, 1000];

/// An integer below 2^20 plus or minus 2^k stays an exact integer below
/// 2^53 for k up to 52, so the differences are unchanged.
const OFFSETS: [f64; 4] = [0.0, 1048576.0, -4294967296.0, 4503599627370496.0];

fn scaled(x: i64, power: i32) -> f64 {
    // In two steps, since 2^-1074 is not a normal number.
    x as f64 * 2.0f64.powi(power / 2) * 2.0f64.powi(power - power / 2)
}

#[test]
fn orient2d_matches_integer_determinants_everywhere() {
    let mut rng = Seeded(2);
    let mut zeros = 0;
    for _ in 0..4000 {
        let (a, b, c) = if rng.next().is_multiple_of(2) {
            let bound = [2, 8, 1 << 19][(rng.next() % 3) as usize];
            let mut p = || [rng.int(bound), rng.int(bound)];
            (p(), p(), p())
        } else {
            let (a, b) = ([rng.int(64), rng.int(64)], [rng.int(64), rng.int(64)]);
            let s = rng.int(1 << 12);
            let mut nudge = || rng.int(1);
            let c = [0, 1].map(|i| a[i] + s * (b[i] - a[i]) + nudge());
            (a, b, c)
        };
        let exact = det2(a, b, c);
        zeros += usize::from(exact == Sign::Zero);
        for power in SCALES {
            let f = |q: [i64; 2]| q.map(|x| scaled(x, power));
            assert_eq!(
                orient2d(f(a), f(b), f(c)),
                Some(exact),
                "{a:?} {b:?} {c:?} 2^{power}"
            );
        }
        for offset in OFFSETS {
            let f = |q: [i64; 2]| q.map(|x| x as f64 + offset);
            assert_eq!(
                orient2d(f(a), f(b), f(c)),
                Some(exact),
                "{a:?} {b:?} {c:?} +{offset}"
            );
        }
    }
    // The sweep is only a test of degenerate input if it has plenty.
    assert!(zeros > 250, "{zeros}");
}

#[test]
fn orient3d_matches_integer_determinants_everywhere() {
    let mut rng = Seeded(3);
    let mut zeros = 0;
    for _ in 0..4000 {
        let (a, b, c, d) = if rng.next().is_multiple_of(2) {
            let bound = [1, 4, 1 << 19][(rng.next() % 3) as usize];
            let mut p = || [rng.int(bound), rng.int(bound), rng.int(bound)];
            (p(), p(), p(), p())
        } else {
            let mut p = || [rng.int(64), rng.int(64), rng.int(64)];
            let (a, b, c) = (p(), p(), p());
            let (s, t) = (rng.int(1 << 12), rng.int(1 << 12));
            let mut nudge = || rng.int(1);
            let d = [0, 1, 2].map(|i| a[i] + s * (b[i] - a[i]) + t * (c[i] - a[i]) + nudge());
            (a, b, c, d)
        };
        let exact = det3(a, b, c, d);
        zeros += usize::from(exact == Sign::Zero);
        for power in SCALES {
            let f = |q: [i64; 3]| q.map(|x| scaled(x, power));
            let answer = orient3d(f(a), f(b), f(c), f(d));
            assert_eq!(answer, Some(exact), "{a:?} {b:?} {c:?} {d:?} 2^{power}");
        }
        for offset in OFFSETS {
            let f = |q: [i64; 3]| q.map(|x| x as f64 + offset);
            let answer = orient3d(f(a), f(b), f(c), f(d));
            assert_eq!(answer, Some(exact), "{a:?} {b:?} {c:?} {d:?} +{offset}");
        }
    }
    assert!(zeros > 250, "{zeros}");
}

// Products that underflow can flip a plain f64 determinant while its error
// bound says it is safe, which is why the filter is only used on moderate
// differences. With d at the origin, the term from a is 2^1000 times
// (0 - 2^-1080), which is -2^-80 but whose inner product underflows to 0;
// the term from b is 2^-100. Exactly, the determinant is -2^-80 + 2^-100,
// so d is on the positive side. In f64 it reads as +2^-100, with a bound
// far below that.
#[test]
fn underflowing_products_do_not_fool_the_filter() {
    let p = |e: i32| 2.0f64.powi(e);
    let (a, b, c) = (
        [p(1000), 0.0, p(440)],
        [1.0, 0.0, p(-540)],
        [0.0, p(-540), 0.0],
    );
    let d = [0.0, 0.0, 0.0];
    assert_eq!(orient3d(a, b, c, d), Some(Sign::Positive));
}

/// Nearly collinear triples whose `f64` determinant has the wrong sign by
/// more than 1ε of the products' size, but less than the filter's 4ε bound.
/// Found by a search against exact rationals; they guard the size of the
/// filter's bound, which a margin of 1ε would get wrong.
#[test]
fn the_filter_bound_is_wide_enough() {
    let cases = [
        (
            [-56.21149559961471, -47.543934007240864],
            [27.617889964145903, -11.19867469714572],
            [175.73412248320608, 53.01893637964113],
        ),
        (
            [62509.285096993815, 45596.216120814],
            [124873.83789140187, 95178.62793194194],
            [-11689.045583965737, -13394.54101087922],
        ),
    ];
    for (a, b, c) in cases {
        // What plain f64 computes, to show the case is a real trap.
        let naive = (a[0] - c[0]) * (b[1] - c[1]) - (a[1] - c[1]) * (b[0] - c[0]);
        assert!(naive < 0.0, "{a:?} {b:?} {c:?}");
        assert_eq!(orient2d(a, b, c), Some(Sign::Positive), "{a:?} {b:?} {c:?}");
        assert_eq!(orient2d(b, a, c), Some(Sign::Negative), "{a:?} {b:?} {c:?}");
    }
}

/// The 3D twin of the case above: `d` nearly in the plane of `a`, `b`, `c`,
/// where `f64` rounding of the filter's own expression puts the determinant
/// on the wrong side by more than 2ε of its permanent. Found by a search
/// against exact rationals; they guard the size of the 8ε bound.
#[test]
fn the_3d_filter_bound_is_wide_enough() {
    let cases = [
        (
            [
                -0.03177840652619042,
                -0.0388865960053803,
                0.03726928086195096,
            ],
            [
                -0.02686162763814716,
                0.04347161633857949,
                0.027586503489742814,
            ],
            [
                0.051949166121196905,
                0.05573835412385665,
                -0.06228016312798841,
            ],
            [
                0.004782121342554454,
                0.05258266161757342,
                -0.008705462965442681,
            ],
            Sign::Positive,
        ),
        (
            [31.59444039099521, -28.638690375671153, 28.722262171313773],
            [-24.600611366377237, -31.65319247150161, -10.406363443619036],
            [-9.606231909199366, -6.394274675818416, 2.9705496417892903],
            [-2.6423420156992368, -21.594565676719053, 5.949513584971905],
            Sign::Negative,
        ),
    ];
    let flip = |s: Sign| match s {
        Sign::Positive => Sign::Negative,
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
    };
    for (a, b, c, d, side) in cases {
        assert_eq!(orient3d(a, b, c, d), Some(side), "{d:?}");
        assert_eq!(orient3d(b, a, c, d), Some(flip(side)), "{d:?}");
    }
}
