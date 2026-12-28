//! `NurbsCurve::nearest_point` against a brute-force sampler.
//!
//! The oracle samples every knot span densely and polishes the best sample by
//! golden-section search, so it shares no code or method with the library's
//! scan and Newton steps. Ambiguity is `<=` the linear tolerance: two feet
//! more than the tolerance apart whose distances differ by exactly the
//! tolerance or less are a tie.

use geometry::{Circle, Frame, GeometryError, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsCurve};

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn tol(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-9).unwrap()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn polyline(points: &[Point3]) -> NurbsCurve {
    let n = points.len();
    let mut k = vec![0.0];
    k.extend((0..n).map(|i| i as f64));
    k.push((n - 1) as f64);
    NurbsCurve::new(knots(1, &k), points.to_vec(), vec![1.0; n]).unwrap()
}

/// A wavy cubic in space with four interior knots.
fn wavy() -> NurbsCurve {
    let pts = [
        p3(0.0, 0.0, 0.0),
        p3(1.0, 3.0, 0.5),
        p3(2.0, -2.0, 1.0),
        p3(3.0, 2.5, -1.0),
        p3(4.0, -3.0, 0.0),
        p3(5.0, 3.0, 1.5),
        p3(6.0, 0.0, 0.0),
        p3(7.0, 1.0, 2.0),
    ];
    let k = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0];
    NurbsCurve::new(knots(3, &k), pts.to_vec(), vec![1.0; 8]).unwrap()
}

/// A rational quadratic quarter of the unit circle, at parameters 0 to 1.
fn quarter() -> NurbsCurve {
    NurbsCurve::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![p3(1.0, 0.0, 0.0), p3(1.0, 1.0, 0.0), p3(0.0, 1.0, 0.0)],
        vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
    )
    .unwrap()
}

fn full_circle(radius: f64) -> NurbsCurve {
    let frame = Frame::new(
        p3(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap();
    let domain = ParameterRange::new(0.0, std::f64::consts::TAU).unwrap();
    let circle = Circle::new(frame, radius, domain, Tolerance::default()).unwrap();
    NurbsCurve::from_circle(&circle).unwrap()
}

/// The least distance from `p` to the curve, by sampling and refining.
fn oracle(curve: &NurbsCurve, p: Point3) -> f64 {
    let d = |u: f64| dist(curve.point_at(u).unwrap(), p);
    let mut edges = vec![curve.domain().start()];
    edges.extend(curve.knots().as_slice().iter().copied());
    edges.dedup();
    let mut best = f64::INFINITY;
    for pair in edges.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let n = 500;
        let step = (b - a) / n as f64;
        for i in 0..=n {
            let u = if i == n { b } else { a + step * i as f64 };
            let here = d(u);
            if here > best + 0.01 * (1.0 + best) {
                continue;
            }
            let (mut lo, mut hi) = ((u - step).max(a), (u + step).min(b));
            for _ in 0..60 {
                let m1 = lo + (hi - lo) / 3.0;
                let m2 = hi - (hi - lo) / 3.0;
                if d(m1) < d(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            best = best.min(d(lo)).min(here);
        }
    }
    best
}

fn check(curve: &NurbsCurve, p: Point3) {
    let found = curve.nearest_point(p, tol(1e-9)).unwrap();
    let domain = curve.domain();
    assert!(found.parameter >= domain.start() && found.parameter <= domain.end());
    let at = curve.point_at(found.parameter).unwrap();
    assert!((dist(at, p) - found.distance).abs() <= 1e-12 * (1.0 + found.distance));
    let best = oracle(curve, p);
    assert!(
        found.distance <= best + 1e-9,
        "{p:?}: found {} but the oracle has {best}",
        found.distance
    );
}

/// Points of a fixed pseudo-random cloud around `[-2, 9] x [-5, 5] x [-3, 3]`.
fn cloud(n: usize) -> Vec<Point3> {
    let mut s = 0x2545_F491_4F6C_DD1Du64;
    let mut next = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| {
            p3(
                -2.0 + 11.0 * next(),
                -5.0 + 10.0 * next(),
                -3.0 + 6.0 * next(),
            )
        })
        .collect()
}

#[test]
fn a_wavy_cubic_matches_the_oracle_over_a_cloud() {
    let curve = wavy();
    for p in cloud(60) {
        check(&curve, p);
    }
}

#[test]
fn a_rational_arc_matches_the_oracle_over_a_cloud() {
    let curve = quarter();
    for p in cloud(60) {
        let p = p3(p.x / 4.0, p.y / 4.0, p.z / 8.0);
        if p.x.hypot(p.y) > 0.01 {
            check(&curve, p);
        }
    }
}

#[test]
fn points_on_the_curve_give_distance_zero_at_their_parameter() {
    let curve = wavy();
    for i in 0..=50 {
        let u = 5.0 * i as f64 / 50.0;
        let p = curve.point_at(u).unwrap();
        let found = curve.nearest_point(p, tol(1e-9)).unwrap();
        assert!(found.distance <= 1e-9, "u = {u}: {}", found.distance);
        assert!(dist(curve.point_at(found.parameter).unwrap(), p) <= 1e-9);
    }
}

#[test]
fn a_point_off_the_curve_along_the_normal_comes_back_to_the_foot() {
    let curve = quarter();
    for i in 1..20 {
        let u = i as f64 / 20.0;
        let foot = curve.point_at(u).unwrap();
        for offset in [0.25, -0.25, 3.0] {
            let p = p3(foot.x * (1.0 + offset), foot.y * (1.0 + offset), 0.0);
            let found = curve.nearest_point(p, tol(1e-9)).unwrap();
            assert!(
                (found.parameter - u).abs() <= 1e-9,
                "u = {u}: {}",
                found.parameter
            );
            assert!((found.distance - offset.abs()).abs() <= 1e-9);
        }
    }
}

#[test]
fn a_point_beyond_either_end_clamps_to_the_end() {
    let curve = quarter();
    let start = curve.nearest_point(p3(3.0, -1.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(start.parameter, 0.0);
    assert!((start.distance - 2.0f64.hypot(1.0)).abs() <= 1e-12);
    let end = curve.nearest_point(p3(-1.0, 3.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(end.parameter, 1.0);
    assert!((end.distance - 2.0f64.hypot(1.0)).abs() <= 1e-12);
}

#[test]
fn the_normal_at_an_end_is_the_boundary_between_clamped_and_interior() {
    // The tangent of the straight segment is along x, so the normal at the
    // start is the line x = 0: a point on it has its foot at the start; just
    // before it the foot is still the start, just after it is inside.
    let curve = polyline(&[p3(0.0, 0.0, 0.0), p3(4.0, 0.0, 0.0)]);
    let on = curve.nearest_point(p3(0.0, 2.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(on.parameter, 0.0);
    let under = curve.nearest_point(p3(-1e-9, 2.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(under.parameter, 0.0);
    let over = curve.nearest_point(p3(1e-3, 2.0, 0.0), tol(1e-9)).unwrap();
    assert!((over.parameter - 1e-3 / 4.0).abs() <= 1e-12);
    let last = curve.nearest_point(p3(4.0, 2.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(last.parameter, 1.0);
}

#[test]
fn a_corner_between_spans_can_be_the_foot() {
    let curve = polyline(&[p3(0.0, 0.0, 0.0), p3(2.0, 0.0, 0.0), p3(2.0, 2.0, 0.0)]);
    let found = curve.nearest_point(p3(3.0, -1.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(found.parameter, 1.0);
    assert!((found.distance - 2.0f64.sqrt()).abs() <= 1e-12);
}

#[test]
fn a_closed_curve_gives_the_start_for_a_foot_on_the_seam() {
    let curve = full_circle(2.0);
    let found = curve.nearest_point(p3(5.0, 0.0, 0.0), tol(1e-9)).unwrap();
    assert_eq!(found.parameter, curve.domain().start());
    assert!((found.distance - 3.0).abs() <= 1e-12);
}

#[test]
fn a_closed_curve_is_right_either_side_of_its_seam() {
    let curve = full_circle(2.0);
    let end = curve.domain().end();
    for dy in [-1e-3, -1e-6, -1e-9, 1e-9, 1e-6, 1e-3] {
        let found = curve.nearest_point(p3(5.0, dy, 0.0), tol(1e-12)).unwrap();
        let at = curve.point_at(found.parameter).unwrap();
        assert!(at.y.signum() == dy.signum() || at.y.abs() <= 1e-9);
        assert!(found.parameter >= curve.domain().start() && found.parameter <= end);
        assert!((found.distance - (5.0f64.hypot(dy) - 2.0)).abs() <= 1e-9);
    }
}

// Ends within the tolerance make a curve closed, so an open one that short has a
// seam it never comes back over: the distance can rise or fall all along it.
#[test]
fn a_curve_no_longer_than_the_tolerance_gives_its_nearer_end() {
    let short = polyline(&[p3(0.0, 0.0, 0.0), p3(0.25, 0.0, 0.0)]);
    for linear in [0.2, 0.25, 0.5] {
        for (x, end) in [(10.0, 1.0), (-10.0, 0.0)] {
            let found = short.nearest_point(p3(x, 3.0, 0.0), tol(linear)).unwrap();
            assert_eq!(found.parameter, end, "at {linear} from {x}");
        }
    }
}

#[test]
fn the_centre_of_a_spline_circle_is_ambiguous() {
    let curve = full_circle(2.0);
    let p = p3(0.0, 0.0, 0.0);
    assert!(matches!(
        curve.nearest_point(p, tol(1e-6)),
        Err(GeometryError::AmbiguousNearest { point }) if point == p
    ));
}

/// Two walls joined by a ceiling; `(0, 0.5)` is 1 from each wall.
fn staple() -> NurbsCurve {
    polyline(&[
        p3(-1.0, 0.0, 0.0),
        p3(-1.0, 2.0, 0.0),
        p3(1.0, 2.0, 0.0),
        p3(1.0, 0.0, 0.0),
    ])
}

#[test]
fn two_equally_near_feet_are_ambiguous() {
    let p = p3(0.0, 0.5, 0.0);
    assert!(matches!(
        staple().nearest_point(p, tol(1e-6)),
        Err(GeometryError::AmbiguousNearest { point }) if point == p
    ));
}

#[test]
fn a_tie_within_the_tolerance_is_ambiguous_and_beyond_it_is_not() {
    let curve = staple();
    let t = tol(1e-3);
    // The distances to the walls are 1 + x and 1 - x: they differ by 2x.
    let under = curve.nearest_point(p3(0.5e-3 - 1e-9, 0.5, 0.0), t);
    assert!(matches!(under, Err(GeometryError::AmbiguousNearest { .. })));
    let over = curve.nearest_point(p3(0.5e-3 + 1e-9, 0.5, 0.0), t).unwrap();
    assert!((over.parameter - 2.75).abs() <= 1e-9);
    let mirrored = curve
        .nearest_point(p3(-0.5e-3 - 1e-9, 0.5, 0.0), t)
        .unwrap();
    assert!((mirrored.parameter - 0.25).abs() <= 1e-9);
}

#[test]
fn a_foot_that_is_not_a_local_minimum_does_not_make_a_tie() {
    // The corner at (2, 0) is a knot but not a local minimum of the distance
    // from this point, so the foot on the first segment is the single answer.
    let curve = polyline(&[p3(0.0, 0.0, 0.0), p3(2.0, 0.0, 0.0), p3(2.0, 2.0, 0.0)]);
    let found = curve.nearest_point(p3(1.0, 1e-4, 0.0), tol(1e-3)).unwrap();
    assert!((found.parameter - 0.5).abs() <= 1e-9);
}

#[test]
fn a_point_that_is_not_finite_is_refused() {
    let curve = quarter();
    for p in [p3(f64::NAN, 0.0, 0.0), p3(0.0, f64::INFINITY, 0.0)] {
        assert!(matches!(
            curve.nearest_point(p, tol(1e-6)),
            Err(GeometryError::NonFinitePoint)
        ));
    }
}

#[test]
fn a_distance_too_large_for_an_f64_is_an_overflow() {
    let curve = quarter();
    assert!(matches!(
        curve.nearest_point(p3(f64::MAX, f64::MAX, 0.0), tol(1e-6)),
        Err(GeometryError::Overflow)
    ));
}

#[test]
fn curves_of_degree_one_to_five_match_the_oracle() {
    for degree in 1..=5usize {
        let n = degree + 3;
        let mut k = vec![0.0; degree + 1];
        k.extend((1..n - degree).map(|i| i as f64));
        k.extend(vec![(n - degree) as f64; degree + 1]);
        let pts: Vec<Point3> = (0..n)
            .map(|i| {
                p3(
                    i as f64,
                    if i % 2 == 0 { 1.5 } else { -1.5 },
                    0.3 * i as f64,
                )
            })
            .collect();
        let curve = NurbsCurve::new(knots(degree, &k), pts, vec![1.0; n]).unwrap();
        for p in cloud(12) {
            check(&curve, p3(p.x * 0.6, p.y, p.z));
        }
    }
}

#[test]
fn a_corner_at_the_seam_of_a_closed_curve_is_the_foot_at_the_start() {
    let square = polyline(&[
        p3(0.0, 0.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(2.0, 2.0, 0.0),
        p3(0.0, 2.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let found = square
        .nearest_point(p3(-1.0, -1.0, 0.0), tol(1e-6))
        .unwrap();
    assert_eq!(found.parameter, 0.0);
    assert!((found.distance - 2.0f64.sqrt()).abs() <= 1e-12);
    let up = square.nearest_point(p3(-1.0, 1.0, 0.0), tol(1e-6)).unwrap();
    assert!((up.parameter - 3.5).abs() <= 1e-12);
}

#[test]
fn the_ends_of_an_open_curve_are_not_one_foot() {
    // Ends 1e-3 apart, tolerance 1e-6: open, so each end can be nearest.
    let open = polyline(&[p3(0.0, 0.0, 0.0), p3(0.0, 5.0, 0.0), p3(1e-3, 0.0, 0.0)]);
    let near_end = open.nearest_point(p3(1.0, -1.0, 0.0), tol(1e-6)).unwrap();
    assert_eq!(near_end.parameter, 2.0);
}

#[test]
fn a_foot_at_the_seam_corner_perpendicular_to_the_last_edge_is_the_start() {
    // The last edge runs down x = 0, and `(-1, 0)` is straight out from its
    // end: the derivative of the distance is exactly zero there, which `<=`
    // counts as a minimum. The start and the end are one point, and the start
    // is the answer.
    let square = polyline(&[
        p3(0.0, 0.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(2.0, 2.0, 0.0),
        p3(0.0, 2.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let found = square.nearest_point(p3(-1.0, 0.0, 0.0), tol(1e-6)).unwrap();
    assert_eq!(found.parameter, 0.0);
    assert_eq!(found.distance, 1.0);
}

/// Two walls `half_width` either side of the axis, joined by a ceiling.
fn walls(half_width: f64) -> NurbsCurve {
    polyline(&[
        p3(-half_width, 0.0, 0.0),
        p3(-half_width, 2.0, 0.0),
        p3(half_width, 2.0, 0.0),
        p3(half_width, 0.0, 0.0),
    ])
}

#[test]
fn two_feet_exactly_the_tolerance_apart_are_one_foot_and_beyond_it_two() {
    let t = tol(0.5);
    let at = walls(0.25).nearest_point(p3(0.0, 0.5, 0.0), t).unwrap();
    assert!((at.parameter - 0.25).abs() <= 1e-12);
    let over = walls(0.25 + 1e-9).nearest_point(p3(0.0, 0.5, 0.0), t);
    assert!(matches!(over, Err(GeometryError::AmbiguousNearest { .. })));
}

#[test]
fn distances_exactly_the_tolerance_apart_are_a_tie_and_beyond_it_are_not() {
    let t = tol(0.25);
    // Distances 1.125 and 0.875, exact in binary.
    let at = walls(1.0).nearest_point(p3(0.125, 0.5, 0.0), t);
    assert!(matches!(at, Err(GeometryError::AmbiguousNearest { .. })));
    let over = walls(1.0)
        .nearest_point(p3(0.125 + 1e-9, 0.5, 0.0), t)
        .unwrap();
    assert!((over.parameter - 2.75).abs() <= 1e-9);
}

#[test]
fn ends_exactly_the_tolerance_apart_are_a_closed_curve_and_beyond_it_are_open() {
    let t = tol(0.5);
    let shape = |gap: f64| polyline(&[p3(0.0, 0.0, 0.0), p3(0.0, 5.0, 0.0), p3(gap, 0.0, 0.0)]);
    let p = p3(20.0, 0.0, 0.0);
    let closed = shape(0.5).nearest_point(p, t).unwrap();
    assert_eq!(closed.parameter, 0.0);
    let open = shape(0.5 + 1e-9).nearest_point(p, t).unwrap();
    assert_eq!(open.parameter, 2.0);
}

#[test]
fn a_bezier_of_degree_seven_with_close_minima_matches_the_oracle() {
    let pts: Vec<Point3> = (0..8)
        .map(|i| p3(i as f64, if i % 2 == 0 { 2.0 } else { -2.0 }, 0.0))
        .collect();
    let mut k = vec![0.0; 8];
    k.extend(vec![1.0; 8]);
    let curve = NurbsCurve::new(knots(7, &k), pts, vec![1.0; 8]).unwrap();
    let mut s = 12345u64;
    for _ in 0..40 {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let x = 7.0 * ((s >> 33) as f64 / (1u64 << 31) as f64);
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let y = 0.6 * ((s >> 33) as f64 / (1u64 << 31) as f64) - 0.3;
        check(&curve, p3(x, y, 0.0));
    }
}

#[test]
fn two_minima_a_few_sample_steps_apart_are_both_found() {
    // The parabola y = x^2 over x in [-1.2, 2.8] as one quadratic span. A
    // point just above its centre of curvature, 0.5, has two feet, here
    // 0.3 apart in x, about two steps of the 24 samples; the nearer one flips
    // with the sign of the point's x. Feet closer than a step can be missed:
    // docs/enhancements.md.
    let curve = NurbsCurve::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![p3(-1.2, 1.44, 0.0), p3(0.8, -3.36, 0.0), p3(2.8, 7.84, 0.0)],
        vec![1.0; 3],
    )
    .unwrap();
    for x in [-1e-3, -5e-4, 5e-4, 1e-3] {
        check(&curve, p3(x, 0.5 + 0.0225, 0.0));
    }
}
