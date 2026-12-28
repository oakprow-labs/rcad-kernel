//! Boundary cases of `derivative_bounds`: the orders at and just above each
//! degree, a weight one ulp away from the others, weights and knots at the ends
//! of their range, and coordinates near the largest `f64`.
//!
//! The case at a threshold, the one just under and the one just over are made
//! with `f64::next_down` and `f64::next_up`.

use super::fixtures::*;
use geometry::{Point3, Side, Surface};
use rcad_nurbs::{KnotVector, MAX_DEGREE, NurbsError, NurbsSurface};

/// The relative slack for rounding.
const SLACK: f64 = 1e-12;

type Bounds = [[f64; 5]; 5];

fn entries() -> impl Iterator<Item = (usize, usize)> {
    (0..25).map(|n| (n / 5, n % 5))
}

fn surface(u: KnotVector, v: KnotVector, points: &[[f64; 3]], weights: &[f64]) -> NurbsSurface {
    let points = points.iter().map(|&[x, y, z]| Point3::new(x, y, z));
    NurbsSurface::new(u, v, points.collect(), weights.to_vec()).unwrap()
}

/// One Bezier patch over the unit square. No partial up to its degrees is 0.
fn patch((p, q): (usize, usize), weights: &[f64]) -> NurbsSurface {
    let points: Vec<[f64; 3]> = (0..(p + 1) * (q + 1))
        .map(|n| {
            let (i, j) = (n / (q + 1), n % (q + 1));
            let z = (1 + i.pow(p as u32)) * (1 + j.pow(q as u32));
            [2.0 * i as f64, 3.0 * j as f64, z as f64]
        })
        .collect();
    let unit = (0.0, 1.0);
    surface(piece(p, unit), piece(q, unit), &points, weights)
}

/// Degrees under, at and over the highest order.
fn degrees() -> impl Iterator<Item = (usize, usize)> {
    [(1, 1), (1, 3), (2, 1), (3, 4), (4, 3), (4, 5), (5, 4)].into_iter()
}

/// A patch of degree 1 by 1 over the unit square, with corners at `(0, 0)`,
/// `(0, 1)`, `(1, 0)` and `(1, 1)`.
fn bilinear(corners: [[f64; 3]; 4], weights: [f64; 4]) -> Result<Bounds, NurbsError> {
    let unit = || piece(1, (0.0, 1.0));
    surface(unit(), unit(), &corners, &weights).derivative_bounds()
}

// ---- orders against the degrees ----

/// Threshold: order `i` against the degree `p` in `u`, and `j` against `q` in
/// `v`, for equal weights. The bound is positive for `i <= p` and `j <= q`, and
/// exactly 0 for `i > p` or `j > q`. Equal weights other than 1, down to the
/// smallest there is, give the same bits: over their largest, each is exactly 1.
#[test]
fn equal_weights_make_the_orders_above_a_degree_exactly_zero() {
    for (p, q) in degrees() {
        let with = |w: f64| {
            patch((p, q), &vec![w; (p + 1) * (q + 1)])
                .derivative_bounds()
                .unwrap()
        };
        let bounds = with(1.0);
        for (i, j) in entries() {
            let bound = bounds[i][j];
            if i <= p && j <= q {
                assert!(bound > 0.0, "degrees {p}, {q}: ({i}, {j}): {bound}");
            } else {
                assert_eq!(bound, 0.0, "degrees {p}, {q}: ({i}, {j})");
            }
        }
        for w in [2.5, 1e-3, 1e6, SUB, f64::MAX] {
            assert_eq!(with(w), bounds, "degrees {p}, {q}, weight {w:e}");
        }
    }
}

/// With one weight different, by as little as an ulp, the quotient rule brings
/// in the lower orders. The bounds don't jump there.
#[test]
fn one_different_weight_makes_every_entry_positive() {
    for (p, q) in degrees() {
        let count = (p + 1) * (q + 1);
        let equal = patch((p, q), &vec![1.0; count])
            .derivative_bounds()
            .unwrap();
        for at in 0..count {
            for other in [2.0, 0.5, 1.0_f64.next_up(), 1.0_f64.next_down()] {
                let mut weights = vec![1.0; count];
                weights[at] = other;
                let bounds = patch((p, q), &weights).derivative_bounds().unwrap();
                let what = format!("degrees {p}, {q}, weight {at} = {other}");
                assert!(bounds.iter().flatten().all(|&b| b > 0.0), "{what}");
                if (other - 1.0).abs() > 1e-9 {
                    continue;
                }
                for (i, j) in entries() {
                    let (a, b) = (bounds[i][j], equal[i][j]);
                    // An ulp of a weight, times twice the degree for each order.
                    let ulps = (2.0 * p as f64).powi(i as i32) * (2.0 * q as f64).powi(j as i32);
                    let allowed = 8.0 * f64::EPSILON * ulps * equal[0][0];
                    assert!((a - b).abs() <= allowed, "{what}: ({i}, {j}): {a} and {b}");
                }
            }
        }
    }
}

/// At the highest degrees, the patch `(25 u, 25 v, 0)`. Its control points are
/// whole numbers, so no difference is rounded.
#[test]
fn the_highest_degrees_are_bounded() {
    let n = MAX_DEGREE + 1;
    let points: Vec<[f64; 3]> = (0..n * n)
        .map(|k| [(k / n) as f64, (k % n) as f64, 0.0])
        .collect();
    let knots = || piece(MAX_DEGREE, (0.0, 1.0));
    let s = surface(knots(), knots(), &points, &vec![1.0; n * n]);
    let mut expected = [[0.0; 5]; 5];
    (expected[1][0], expected[0][1]) = (25.0, 25.0);
    expected[0][0] = 25.0_f64.hypot(25.0);
    assert_eq!(s.derivative_bounds(), Ok(expected));
}

// ---- breaks ----

/// `net` has a double knot at `u = 0.75` and a single one at `v = 0.5`. The
/// bounds hold where they cross, from each of the four sides and one ulp away.
#[test]
fn the_bounds_hold_where_two_breaks_cross_and_one_ulp_from_it() {
    let s = net(1.0, 1.0);
    let bounds = s.derivative_bounds().unwrap();
    let sides = |t: f64| {
        [
            (t, Side::Before),
            (t, Side::After),
            (t.next_down(), Side::After),
            (t.next_up(), Side::After),
        ]
    };
    for (u, us) in sides(0.75) {
        for (v, vs) in sides(0.5) {
            let d = s.derivatives_from(u, v, 8, us, vs).unwrap();
            for (i, j) in entries().skip(1) {
                let length = d.get(i, j).unwrap().length();
                assert!(
                    length <= bounds[i][j] * (1.0 + SLACK),
                    "({i}, {j}) at ({u}, {v}): {length}"
                );
            }
        }
    }
}

// ---- weights ----

/// A uniform scale of the weights leaves a rational surface alone, at any size
/// of the weights.
#[test]
fn scaling_all_weights_leaves_every_entry_alone() {
    let expected = net(1.0, 1.0).derivative_bounds().unwrap();
    for by in [-1020, -300, 1, 300, 1020] {
        let s = net_with_weights(scaled_weights(by));
        assert_eq!(s.derivative_bounds(), Ok(expected), "by 2^{by}");
    }
}

/// Entry `(i, j)` grows as the `(i + j)`-th power of the ratio of the weights.
/// With one weight of `w` at a corner, entry `(4, 4)` is `524160 / w^8` (worked
/// in fractions): 5.2e301 at `w = 1e-37`, and at 1e-38 no `f64` holds it. So it
/// goes on, never NaN, to weights whose ratio is subnormal and then 0.
#[test]
fn weights_too_far_apart_are_an_overflow() {
    let corners = [[0.0; 3], [0.0; 3], [0.0; 3], [3.0, 4.0, 12.0]];
    let bounds = bilinear(corners, [1.0, 1.0, 1.0, 1e-37]).unwrap();
    assert!((bounds[4][4] / 5.2416e301 - 1.0).abs() <= SLACK);
    for w in [1e-38, 1e-200, f64::MIN_POSITIVE, SUB] {
        for at in 0..4 {
            let mut weights = [1.0; 4];
            weights[at] = w;
            assert_eq!(
                bilinear(corners, weights),
                Err(NurbsError::Overflow),
                "{weights:?}"
            );
        }
    }
    for weights in [[f64::MAX, SUB, SUB, SUB], [SUB, SUB, SUB, f64::MAX]] {
        assert_eq!(
            bilinear(corners, weights),
            Err(NurbsError::Overflow),
            "{weights:?}"
        );
    }
}

/// A surface that stays at one point has no partial, whatever its weights: over
/// the largest, the last two have weights that are subnormal and 0.
#[test]
fn a_surface_at_one_point_has_zero_partials() {
    let mut expected = [[0.0; 5]; 5];
    expected[0][0] = 7.0;
    for weights in [
        [1.0; 4],
        [1.0, 3.0, 2.0, 0.5],
        [1.0, SUB, 1.0, SUB],
        [f64::MAX, SUB, SUB, 1.0],
    ] {
        assert_eq!(bilinear([[0.0, 0.0, -7.0]; 4], weights), Ok(expected));
    }
}

/// Threshold: the size of the surface against 0, where every partial vanishes.
/// Just over it, from the smallest `f64` there is, they do not, and neither do
/// they for a surface of one ulp away from the origin.
#[test]
fn a_surface_of_any_size_above_zero_has_a_partial() {
    let check = |from: f64, to: f64| {
        let mut expected = [[0.0; 5]; 5];
        (expected[0][0], expected[1][0]) = (to, to - from);
        let corners = [from, from, to, to].map(|x| [x, 0.0, 0.0]);
        let bounds = bilinear(corners, [1.0; 4]);
        assert_eq!(bounds, Ok(expected), "{from:e} to {to:e}");
    };
    for x in [SUB, f64::MIN_POSITIVE, 1e-300, 1e-12, 1e-9] {
        check(0.0, x);
    }
    check(1.0, 1.0_f64.next_up());
}

// ---- knots ----

/// A polyline in one parameter, over knots with a span from `a` to `b` inside,
/// and a line of length 1 in the other.
fn strip(a: f64, b: f64, third: [f64; 2], in_u: bool) -> Result<Bounds, NurbsError> {
    let along = knots(1, &[-1.0, -1.0, a, b, 3.0, 3.0]);
    let line = [[0.0, 0.0], [1.0, 0.0], third, [2.0, 0.0]];
    let (unit, weights) = (piece(1, (0.0, 1.0)), [1.0; 8]);
    let mut points = Vec::new();
    if in_u {
        for [x, y] in line {
            points.extend([[x, y, 0.0], [x, y, 1.0]]);
        }
        surface(along, unit, &points, &weights).derivative_bounds()
    } else {
        for z in [0.0, 1.0] {
            points.extend(line.map(|[x, y]| [x, y, z]));
        }
        surface(unit, along, &points, &weights).derivative_bounds()
    }
}

/// Two knots one ulp apart, and then a subnormal step apart. A step of 1 mm over
/// the first is huge but has a bound, and over the second it has none. Where the
/// surface doesn't move over the span, neither is a fault.
#[test]
fn a_tiny_span_overflows_only_if_the_surface_moves_over_it() {
    for in_u in [true, false] {
        let first = |b: Bounds| {
            if in_u {
                (b[1][0], b[0][1])
            } else {
                (b[0][1], b[1][0])
            }
        };
        let ulp = |third| strip(1.0, 1.0_f64.next_up(), third, in_u).unwrap();
        // 1 mm over 2^-52.
        assert_eq!(first(ulp([1.0, 1.0])), (4_503_599_627_370_496.0, 1.0));
        // From x = 1 to 2 over an ulp less than 2.
        let (along, across) = first(ulp([1.0, 0.0]));
        assert!((along - 0.5).abs() <= f64::EPSILON, "{along}");
        assert_eq!(across, 1.0);

        let subnormal = |third| strip(0.0, SUB, third, in_u);
        assert_eq!(subnormal([1.0, 1.0]), Err(NurbsError::Overflow));
        assert_eq!(first(subnormal([1.0, 0.0]).unwrap()), (1.0, 1.0));
    }
}

// ---- large coordinates ----

/// Threshold: with corners at `x`, `-x`, `-x` and `x`, `S_uv` is `4x` long, an
/// `f64` for `x <= MAX / 4`. Just over that no `f64` is a bound, though `S_u`
/// and `S_v`, `2x` long, still have one.
#[test]
fn the_mixed_partial_at_the_largest_f64() {
    let twist = |x: f64| {
        let corners = [x, -x, -x, x].map(|x| [x, 0.0, 0.0]);
        bilinear(corners, [1.0; 4])
    };
    let quarter = f64::MAX / 4.0;
    for x in [quarter.next_down(), quarter] {
        let mut expected = [[0.0; 5]; 5];
        (expected[0][0], expected[1][1]) = (x, 4.0 * x);
        (expected[1][0], expected[0][1]) = (2.0 * x, 2.0 * x);
        assert_eq!(twist(x), Ok(expected));
    }
    assert_eq!(twist(quarter.next_up()), Err(NurbsError::Overflow));
}

/// Threshold: a surface from `-x` to `x` in one parameter has a partial of `2x`
/// there, an `f64` for `x <= MAX / 2`.
#[test]
fn the_first_partials_at_the_largest_f64() {
    let half = f64::MAX / 2.0;
    let in_u = |x: f64| bilinear([-x, -x, x, x].map(|x| [x, 0.0, 0.0]), [1.0; 4]);
    let in_v = |x: f64| bilinear([-x, x, -x, x].map(|x| [x, 0.0, 0.0]), [1.0; 4]);
    for x in [half.next_down(), half] {
        assert_eq!(in_u(x).unwrap()[1][0], 2.0 * x);
        assert_eq!(in_v(x).unwrap()[0][1], 2.0 * x);
    }
    assert_eq!(in_u(half.next_up()), Err(NurbsError::Overflow));
    assert_eq!(in_v(half.next_up()), Err(NurbsError::Overflow));
}

/// Entry `(0, 0)` is a bound too. A point at `(x, x, 0)` is `sqrt(2) x` from the
/// origin, which no `f64` holds for `x = MAX`, though the surface stays there
/// and has no partial. At half that it does.
#[test]
fn a_surface_too_far_from_the_origin_is_an_overflow() {
    let at = |x: f64| bilinear([[x, x, 0.0]; 4], [1.0; 4]);
    assert_eq!(at(f64::MAX), Err(NurbsError::Overflow));
    let bounds = at(f64::MAX / 2.0).unwrap();
    assert!(bounds[0][0].is_finite() && bounds[0][0] > f64::MAX / 2.0);
    assert!(entries().skip(1).all(|(i, j)| bounds[i][j] == 0.0));
}

/// Coordinates from `f64::MAX / 256` up to `f64::MAX`, of both signs: the answer
/// is finite or `Overflow`, never NaN and never a panic.
#[test]
fn coordinates_near_the_largest_f64() {
    let mut finite = 0;
    for (p, q) in degrees() {
        for size in [256.0, 4.0, 2.0, 1.0].map(|by| f64::MAX / by) {
            for rational in [false, true] {
                let zigzag: Vec<[f64; 3]> = (0..(p + 1) * (q + 1))
                    .map(|n| {
                        let x = if n % 2 == 0 { size } else { -size };
                        [x, -x, if n % 3 == 1 { size } else { 0.0 }]
                    })
                    .collect();
                let weights: Vec<f64> = (0..zigzag.len())
                    .map(|n| if rational { 1.0 + (n % 3) as f64 } else { 1.0 })
                    .collect();
                let unit = (0.0, 1.0);
                let s = surface(piece(p, unit), piece(q, unit), &zigzag, &weights);
                match s.derivative_bounds() {
                    Ok(bounds) => {
                        finite += 1;
                        let sound = |b: &f64| b.is_finite() && *b >= 0.0;
                        assert!(bounds.iter().flatten().all(sound), "{bounds:?}");
                    }
                    Err(error) => assert_eq!(error, NurbsError::Overflow),
                }
            }
        }
    }
    // Both outcomes turn up.
    assert!(finite > 0 && finite < 7 * 4 * 2, "{finite}");
}
