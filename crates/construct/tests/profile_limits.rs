//! The limits of `Profile::new` part 1: every threshold is tried just under,
//! at, and just over, with the `<` or `<=` choice asserted, and the order in
//! which the errors are reported.
//!
//! Exactness. Most cases use the tolerance `(2^-10, 2^-30)` and coordinates
//! that are small multiples of powers of two. Then end points of axis-aligned
//! lines, means of vertices and differences of coordinates are computed
//! without rounding, so a height `h` put into the input is the distance the
//! rule sees, bit for bit. The limit itself, `0.1 * 2^-10`, is not dyadic, but
//! it is one `f64` and `next_down`/`next_up` of it are its neighbours.

use crate::common;

use common::*;
use geometry::{Circle, Line, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{CreaseError, KnotVector, NurbsCurve, break_angle};
use rcad_construct::{ConstructError, LoopIndex, PLANARITY_FRACTION, Profile, ProfileCurve};
use std::f64::consts::{PI, TAU};

fn dyadic() -> Tolerance {
    Tolerance::new(2f64.powi(-10), 2f64.powi(-30)).unwrap()
}

/// The planarity limit, as the decision defines it: not an oracle, the
/// definition.
fn limit(tol: Tolerance) -> f64 {
    PLANARITY_FRACTION * tol.linear()
}

fn build(
    outer: Vec<ProfileCurve>,
    holes: Vec<Vec<ProfileCurve>>,
    tol: Tolerance,
) -> Result<Profile, ConstructError> {
    Profile::new(outer, holes, tol.angular(), tol)
}

#[track_caller]
fn error_of(result: Result<Profile, ConstructError>) -> ConstructError {
    match result {
        Ok(_) => panic!("expected an error, got a profile"),
        Err(e) => e,
    }
}

#[track_caller]
fn assert_ok(result: Result<Profile, ConstructError>, what: &str) {
    if let Err(e) = result {
        panic!("{what}: expected a profile, got {e:?}");
    }
}

/// A straight line from `a` to `b`, as a `Line`, domain `[0, |b - a|]`. For a
/// line along one axis, with dyadic coordinates, the end point is exact.
fn line(a: [f64; 3], b: [f64; 3], tol: Tolerance) -> ProfileCurve {
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    ProfileCurve::Line(
        Line::new(
            Point3::new(a[0], a[1], a[2]),
            Vector3::new(d[0], d[1], d[2]),
            range(0.0, length),
            tol,
        )
        .unwrap(),
    )
}

/// A degree-1 spline through `points`: its control points are exactly them.
fn polyline_curve(points: &[[f64; 3]]) -> NurbsCurve {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        points.iter().map(|q| p(q[0], q[1], q[2])).collect(),
        vec![1.0; n],
    )
    .unwrap()
}

fn polyline(points: &[[f64; 3]]) -> ProfileCurve {
    ProfileCurve::Spline(polyline_curve(points))
}

/// A degree-1 spline that goes out, stays still for two spans and goes on:
/// the derivative vanishes on both sides of the middle break, so the tangent
/// there is undefined and cutting the spline at its creases fails.
fn undefined_tangent(from: [f64; 3], stay: [f64; 3], to: [f64; 3]) -> ProfileCurve {
    polyline(&[from, stay, stay, stay, to])
}

/// The four lines of an axis-aligned square at height `z`, counterclockwise
/// seen from +z, lower left corner `(x, y)`.
fn square(x: f64, y: f64, side: f64, z: f64, tol: Tolerance) -> Vec<ProfileCurve> {
    let c = [
        [x, y, z],
        [x + side, y, z],
        [x + side, y + side, z],
        [x, y + side, z],
    ];
    (0..4).map(|i| line(c[i], c[(i + 1) % 4], tol)).collect()
}

/// The unit square as four degree-1 splines whose corner heights are `z[i]`.
fn warped_square(z: [f64; 4]) -> Vec<ProfileCurve> {
    let c = [
        [0.0, 0.0, z[0]],
        [1.0, 0.0, z[1]],
        [1.0, 1.0, z[2]],
        [0.0, 1.0, z[3]],
    ];
    (0..4).map(|i| polyline(&[c[i], c[(i + 1) % 4]])).collect()
}

fn flat_outer(tol: Tolerance) -> Vec<ProfileCurve> {
    square(0.0, 0.0, 1.0, 0.0, tol)
}

fn flat_hole(tol: Tolerance) -> Vec<ProfileCurve> {
    square(0.25, 0.25, 0.5, 0.0, tol)
}

/// A unit square, shifted by whole units so that corner `(i + 1) % 4`, the
/// start of curve `i + 1`, is at the origin, with a gap of `g` along x between
/// the end of curve `i` and the start of curve `i + 1`. Whole-unit shifts are
/// exact, and the gap is next to the origin, where `g` itself is exactly
/// representable: the gap the rule sees is `g` and nothing else. As lines, or
/// as degree-1 splines.
fn gapped_square(i: usize, g: f64, as_lines: bool, tol: Tolerance) -> Vec<ProfileCurve> {
    let base = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let at = base[(i + 1) % 4];
    let corner = |j: usize| [base[j % 4][0] - at[0], base[j % 4][1] - at[1], 0.0];
    (0..4)
        .map(|j| {
            let mut a = corner(j);
            let b = corner(j + 1);
            if j == (i + 1) % 4 {
                a[0] += g;
            }
            if as_lines {
                line(a, b, tol)
            } else {
                polyline(&[a, b])
            }
        })
        .collect()
}

#[track_caller]
fn assert_gap(e: ConstructError, which: LoopIndex, index: usize, g: f64) {
    match e {
        ConstructError::Gap {
            which: w,
            index: i,
            distance,
        } => {
            assert_eq!((w, i), (which, index), "{e:?}");
            assert!((distance - g).abs() <= 4.0 * f64::EPSILON * g, "{e:?}");
        }
        other => panic!("expected a Gap, got {other:?}"),
    }
}

fn is_crease_error(e: &ConstructError, which: LoopIndex, index: usize) -> bool {
    matches!(
        e,
        ConstructError::Crease { which: w, index: i, error: CreaseError::Geometry(_) }
            if *w == which && *i == index
    )
}

fn both_tolerances() -> [Tolerance; 2] {
    [dyadic(), tolerance()]
}

// ---------------------------------------------------------------------------
// (1) The decision's constant
// ---------------------------------------------------------------------------

/// The decision: a tenth of the linear tolerance, as a named constant.
#[test]
fn the_planarity_fraction_is_a_tenth() {
    assert_eq!(PLANARITY_FRACTION, 0.1);
    let tol = dyadic();
    // The definition of the limit used by every case below.
    assert_eq!(limit(tol), 0.1 * 2f64.powi(-10));
    assert!(limit(tol) < tol.linear());
}

// ---------------------------------------------------------------------------
// (2) Planarity: strictly below the limit is accepted, the limit is refused
// ---------------------------------------------------------------------------

/// Tries the heights `next_down(limit)`, `limit`, `next_up(limit)` on the
/// input `make(h)`. The first is accepted; the others are refused as
/// `NotPlanar { which, index, distance: h }`: `<`, not `<=`.
#[track_caller]
fn planarity_threshold(
    tol: Tolerance,
    which: LoopIndex,
    index: usize,
    make: impl Fn(f64) -> (Vec<ProfileCurve>, Vec<Vec<ProfileCurve>>),
) {
    let at = limit(tol);
    let (outer, holes) = make(next_down(at));
    assert_ok(build(outer, holes, tol), "just under the limit");
    for h in [at, next_up(at)] {
        let (outer, holes) = make(h);
        assert_eq!(
            error_of(build(outer, holes, tol)),
            ConstructError::NotPlanar {
                which,
                index,
                distance: h
            },
            "height {h:e}"
        );
    }
}

/// (a) A flat outer square at z = 0 and a square hole entirely at z = h. The
/// plane is the outer loop's: the mean of its vertices is (0.5, 0.5, 0) and
/// Newell's vector is (0, 0, c) (every z is 0), so the frame is the world's
/// and the distance of a hole point is `h`, exactly, by dyadic coordinates.
#[test]
fn a_hole_at_the_limit_height_is_refused() {
    for tol in both_tolerances() {
        planarity_threshold(tol, LoopIndex::Hole(0), 0, |h| {
            (flat_outer(tol), vec![square(0.25, 0.25, 0.5, h, tol)])
        });
    }
}

/// The same for the second hole: the first is flat, the index is the caller's
/// curve within it, and the first violating curve is 0.
#[test]
fn the_second_hole_is_named_hole_one() {
    let tol = dyadic();
    planarity_threshold(tol, LoopIndex::Hole(1), 0, |h| {
        (
            flat_outer(tol),
            vec![flat_hole(tol), square(0.125, 0.125, 0.125, h, tol)],
        )
    });
}

/// (b) A saddle outer square, corners at z = +h, -h, +h, -h, as degree-1
/// splines (their control points are the corners, so every distance is seen
/// exactly). Newell's vector is (0, 0, c): every `z_i + z_j` of a neighbour
/// pair is `h - h = 0`, so its x component is 0 exactly, and the y terms
/// `(z_i - z_j)(x_i + x_j)` are `2h, -4h, 2h, 0`, which sum to 0 exactly; the
/// mean z is `((h - h) + h) - h = 0` exactly. The frame is the world's again.
#[test]
fn a_saddle_outer_at_the_limit_height_is_refused() {
    for tol in both_tolerances() {
        planarity_threshold(tol, LoopIndex::Outer, 0, |h| {
            (warped_square([h, -h, h, -h]), vec![])
        });
    }
}

/// (c) A spline in the outer loop whose interior control point is at z = h.
/// Four quadratic splines make a square with its side midpoints as interior
/// control points: z = +h, -h, +h, -h for the midpoints of sides 0..3, the
/// corners at 0. The polygon is symmetric about (0, 0), so the two +h points
/// cancel in Newell's x and y sums (their neighbours are mirror images), as do
/// the two -h points, and the mean z is 0. The x terms are `0, 0, h, h, 0, 0,
/// -h, -h` and the y terms `h, h, 2h, -2h, -h, -h, -2h, 2h`: every partial sum
/// is a small whole multiple of `h`, and exact. The frame is the world's, and
/// the first violating point is the middle control point of curve 0.
#[test]
fn an_interior_control_point_at_the_limit_height_is_refused() {
    fn quadratic(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> ProfileCurve {
        ProfileCurve::Spline(
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![
                    p(a[0], a[1], a[2]),
                    p(b[0], b[1], b[2]),
                    p(c[0], c[1], c[2]),
                ],
                vec![1.0; 3],
            )
            .unwrap(),
        )
    }
    for tol in both_tolerances() {
        planarity_threshold(tol, LoopIndex::Outer, 0, |h| {
            (
                vec![
                    quadratic([-1.0, -1.0, 0.0], [0.0, -1.0, h], [1.0, -1.0, 0.0]),
                    quadratic([1.0, -1.0, 0.0], [1.0, 0.0, -h], [1.0, 1.0, 0.0]),
                    quadratic([1.0, 1.0, 0.0], [0.0, 1.0, h], [-1.0, 1.0, 0.0]),
                    quadratic([-1.0, 1.0, 0.0], [-1.0, 0.0, -h], [-1.0, -1.0, 0.0]),
                ],
                vec![],
            )
        });
    }
}

/// (d) A full circle as a hole, in a plane parallel to the outer's at z = h.
/// Its frame axes are the world's, so the control points of the rational
/// circle have z exactly `h + 0 + 0`: the distance of the first is `h`.
#[test]
fn a_circle_hole_in_a_parallel_plane_at_the_limit_height_is_refused() {
    for tol in both_tolerances() {
        planarity_threshold(tol, LoopIndex::Hole(0), 0, |h| {
            let f = frame(p(0.5, 0.5, h), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
            let hole = Circle::new(f, 0.25, ParameterRange::new(0.0, TAU).unwrap(), tol).unwrap();
            (flat_outer(tol), vec![vec![ProfileCurve::Circle(hole)]])
        });
    }
}

/// The distance is an absolute value: below the plane is the same.
#[test]
fn a_hole_below_the_plane_is_refused_by_its_distance() {
    let tol = dyadic();
    let at = limit(tol);
    assert_ok(
        build(
            flat_outer(tol),
            vec![square(0.25, 0.25, 0.5, -next_down(at), tol)],
            tol,
        ),
        "just under",
    );
    assert_eq!(
        error_of(build(
            flat_outer(tol),
            vec![square(0.25, 0.25, 0.5, -at, tol)],
            tol
        )),
        ConstructError::NotPlanar {
            which: LoopIndex::Hole(0),
            index: 0,
            distance: at
        }
    );
}

/// The index is the first curve with a point at or over the limit, not the
/// worst one: curve 1 reaches the height 0.01, curve 2 the larger 0.02. The
/// distance is that of the first failing point.
#[test]
fn the_lowest_failing_curve_is_reported_not_the_worst() {
    let tol = dyadic();
    assert_eq!(
        error_of(build(
            flat_outer(tol),
            vec![warped_square([0.0, 0.0, 0.01, 0.02])],
            tol
        )),
        ConstructError::NotPlanar {
            which: LoopIndex::Hole(0),
            index: 1,
            distance: 0.01
        }
    );
}

// ---------------------------------------------------------------------------
// (3) The rejected rule
// ---------------------------------------------------------------------------

/// The rejected rule was the whole linear tolerance (or a large part of it).
/// Half of the tolerance is five times the limit and is refused.
#[test]
fn half_the_linear_tolerance_is_refused() {
    for tol in both_tolerances() {
        let h = 0.5 * tol.linear();
        assert!(h > limit(tol));
        assert_eq!(
            error_of(build(
                flat_outer(tol),
                vec![square(0.25, 0.25, 0.5, h, tol)],
                tol
            )),
            ConstructError::NotPlanar {
                which: LoopIndex::Hole(0),
                index: 0,
                distance: h
            }
        );
    }
}

/// The tolerance itself, and just under it, are refused too.
#[test]
fn the_whole_tolerance_is_refused() {
    let tol = dyadic();
    for h in [next_down(tol.linear()), tol.linear(), 0.11 * tol.linear()] {
        assert!(matches!(
            error_of(build(
                flat_outer(tol),
                vec![square(0.25, 0.25, 0.5, h, tol)],
                tol
            )),
            ConstructError::NotPlanar { .. }
        ));
    }
}

// ---------------------------------------------------------------------------
// (4) Gap: Point3::coincides_with, strictly under the tolerance
// ---------------------------------------------------------------------------

/// Tries the gaps `next_down(t)`, `t`, `next_up(t)` on `make(g)`: the first
/// is accepted (`coincides_with` is `<`), the others are a `Gap`.
#[track_caller]
fn gap_threshold(
    tol: Tolerance,
    which: LoopIndex,
    index: usize,
    make: impl Fn(f64) -> (Vec<ProfileCurve>, Vec<Vec<ProfileCurve>>),
) {
    let t = tol.linear();
    let (outer, holes) = make(next_down(t));
    assert_ok(build(outer, holes, tol), "a gap just under the tolerance");
    for g in [t, next_up(t)] {
        let (outer, holes) = make(g);
        assert_gap(error_of(build(outer, holes, tol)), which, index, g);
    }
}

/// Every joint of a square of lines, the wrap-around (index 3, the last
/// curve's end to curve 0) included.
#[test]
fn a_gap_of_the_tolerance_is_refused_at_every_joint_of_lines() {
    for tol in both_tolerances() {
        for i in 0..4 {
            gap_threshold(tol, LoopIndex::Outer, i, |g| {
                (gapped_square(i, g, true, tol), vec![])
            });
        }
    }
}

#[test]
fn a_gap_of_the_tolerance_is_refused_at_every_joint_of_splines() {
    let tol = dyadic();
    for i in 0..4 {
        gap_threshold(tol, LoopIndex::Outer, i, |g| {
            (gapped_square(i, g, false, tol), vec![])
        });
    }
}

/// The gap rule is the distance, not a box: a shift of 0.6 t along x and y
/// is 0.85 t away and accepted; 0.8 t along each is 1.13 t away and refused,
/// though each component is under t. The shifted start is that of curve 0,
/// so the joint is the wrap-around (index 3).
#[test]
fn the_gap_is_a_distance_not_a_box() {
    let tol = dyadic();
    let t = tol.linear();
    let c = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    for (k, accepted) in [(0.6, true), (0.8, false)] {
        let curves: Vec<ProfileCurve> = (0..4)
            .map(|j| {
                let mut a = c[j];
                if j == 0 {
                    a[0] += k * t;
                    a[1] += k * t;
                }
                polyline(&[a, c[(j + 1) % 4]])
            })
            .collect();
        let result = build(curves, vec![], tol);
        if accepted {
            assert_ok(result, "0.85 t apart");
        } else {
            let e = error_of(result);
            assert_gap(e, LoopIndex::Outer, 3, k * t * 2f64.sqrt());
        }
    }
}

/// A loop of one curve compares its own end with its start. A closed square
/// spline whose last control point is `g` along x from its first.
#[test]
fn a_gap_of_a_one_curve_loop_is_between_its_end_and_start() {
    let tol = dyadic();
    gap_threshold(tol, LoopIndex::Outer, 0, |g| {
        (
            vec![polyline(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [g, 0.0, 0.0],
            ])],
            vec![],
        )
    });
}

/// A one-curve hole, the same, reported as `Hole(k)`.
#[test]
fn a_gap_in_a_one_curve_hole_is_named_hole() {
    let tol = dyadic();
    gap_threshold(tol, LoopIndex::Hole(1), 0, |g| {
        (
            flat_outer(tol),
            vec![
                flat_hole(tol),
                vec![polyline(&[
                    [0.0, 0.0, 0.0],
                    [0.5, 0.0, 0.0],
                    [0.5, 0.5, 0.0],
                    [g, 0.0, 0.0],
                ])],
            ],
        )
    });
}

/// A gap in a hole of lines, with another hole before it: `which` is
/// `Hole(1)`, and the index is the caller's curve within that hole.
#[test]
fn a_gap_in_a_hole_is_named_hole_k() {
    let tol = dyadic();
    for i in 0..4 {
        gap_threshold(tol, LoopIndex::Hole(1), i, |g| {
            (
                flat_outer(tol),
                vec![flat_hole(tol), gapped_square(i, g, true, tol)],
            )
        });
    }
}

/// A full circle is a one-curve loop whose end is its start up to rounding
/// of `sin(tau)`: far under the tolerance, so no gap.
#[test]
fn a_full_circle_closes_on_itself() {
    let tol = dyadic();
    let f = frame(p(0.5, 0.5, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let hole = Circle::new(f, 0.25, ParameterRange::new(0.0, TAU).unwrap(), tol).unwrap();
    assert_ok(
        build(flat_outer(tol), vec![vec![ProfileCurve::Circle(hole)]], tol),
        "a full circle hole",
    );
}

// ---------------------------------------------------------------------------
// (5) The crease angle
// ---------------------------------------------------------------------------

#[test]
fn a_crease_angle_outside_zero_to_pi_is_refused() {
    let tol = dyadic();
    for angle in [
        0.0,
        -0.0,
        -1.0,
        f64::NEG_INFINITY,
        next_up(PI),
        4.0,
        f64::INFINITY,
    ] {
        match error_of(Profile::new(flat_outer(tol), vec![], angle, tol)) {
            ConstructError::InvalidCreaseAngle { angle: a } => {
                assert_eq!(a.to_bits(), angle.to_bits());
            }
            other => panic!("angle {angle:e}: {other:?}"),
        }
    }
    match error_of(Profile::new(flat_outer(tol), vec![], f64::NAN, tol)) {
        ConstructError::InvalidCreaseAngle { angle } => assert!(angle.is_nan()),
        other => panic!("{other:?}"),
    }
}

/// The range is `0 < angle <= pi`: pi is accepted, and so is the smallest
/// positive number.
#[test]
fn pi_and_the_smallest_positive_angle_are_accepted() {
    let tol = dyadic();
    for angle in [PI, next_down(PI), f64::MIN_POSITIVE, 5e-324, tol.angular()] {
        assert_ok(
            Profile::new(flat_outer(tol), vec![], angle, tol),
            &format!("angle {angle:e}"),
        );
    }
}

/// A triangle: a spline polyline (0,0) -> (1,0) -> (0,1), one interior
/// corner at the break `u = 1`, and the line back. Counterclockwise, so a
/// later orientation step leaves it alone.
fn triangle(tol: Tolerance) -> (Vec<ProfileCurve>, NurbsCurve) {
    let corner = polyline_curve(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
    (
        vec![
            ProfileCurve::Spline(corner.clone()),
            line([0.0, 1.0, 0.0], [0.0, 0.0, 0.0], tol),
        ],
        corner,
    )
}

/// The crease rule is `angle >= crease_angle` (P4-5's): a crease angle equal
/// to the corner's break angle cuts the spline, `next_down` of it cuts, and
/// `next_up` of it does not. A cut piece is an edge of its own; `sources`
/// names the caller's curve of each.
#[test]
fn a_corner_exactly_at_the_crease_angle_is_cut_and_just_over_is_not() {
    let tol = dyadic();
    let (_, corner) = triangle(tol);
    let a = break_angle(&corner, 1.0, tol).unwrap();
    assert!(a > 2.0 && a < PI, "the corner is 135 degrees: {a}");

    for (angle, pieces) in [(next_down(a), 3), (a, 3), (next_up(a), 2)] {
        let (outer, _) = triangle(tol);
        let profile = Profile::new(outer, vec![], angle, tol).unwrap();
        assert_eq!(
            profile.outer().edges().len(),
            pieces,
            "crease angle {angle:e}"
        );
        let sources: &[usize] = if pieces == 3 { &[0, 0, 1] } else { &[0, 1] };
        assert_eq!(profile.outer().sources(), sources, "crease angle {angle:e}");
    }
    // The usual crease angle, a tiny one, cuts; pi does not.
    let (outer, _) = triangle(tol);
    let cut = Profile::new(outer, vec![], tol.angular(), tol).unwrap();
    assert_eq!(cut.outer().edges().len(), 3);
    let (outer, _) = triangle(tol);
    let whole = Profile::new(outer, vec![], PI, tol).unwrap();
    assert_eq!(whole.outer().edges().len(), 2);
}

/// Lines and circles are never cut, however small the crease angle.
#[test]
fn lines_and_circles_are_never_cut() {
    let tol = dyadic();
    let profile = Profile::new(flat_outer(tol), vec![], f64::MIN_POSITIVE, tol).unwrap();
    assert_eq!(profile.outer().edges().len(), 4);
    assert_eq!(profile.outer().sources(), &[0, 1, 2, 3]);
}

// ---------------------------------------------------------------------------
// (6) Empty loops
// ---------------------------------------------------------------------------

#[test]
fn an_empty_outer_is_refused() {
    let tol = dyadic();
    assert_eq!(
        error_of(build(vec![], vec![], tol)),
        ConstructError::EmptyLoop {
            which: LoopIndex::Outer
        }
    );
    // Holes do not help it.
    assert_eq!(
        error_of(build(vec![], vec![flat_hole(tol)], tol)),
        ConstructError::EmptyLoop {
            which: LoopIndex::Outer
        }
    );
}

#[test]
fn an_empty_hole_is_named_by_its_position() {
    let tol = dyadic();
    for (holes, k) in [
        (vec![vec![]], 0),
        (vec![flat_hole(tol), vec![]], 1),
        (vec![flat_hole(tol), vec![], flat_hole(tol)], 1),
        (vec![flat_hole(tol), flat_hole(tol), vec![]], 2),
    ] {
        assert_eq!(
            error_of(build(flat_outer(tol), holes, tol)),
            ConstructError::EmptyLoop {
                which: LoopIndex::Hole(k)
            }
        );
    }
}

/// No holes at all is fine.
#[test]
fn no_holes_is_not_an_empty_loop() {
    let tol = dyadic();
    let profile = build(flat_outer(tol), vec![], tol).unwrap();
    assert!(profile.holes().is_empty());
}

// ---------------------------------------------------------------------------
// (7) NoPlane
// ---------------------------------------------------------------------------

/// Two lines out and back: no area, Newell's vector is exactly 0.
#[test]
fn a_loop_out_and_back_has_no_plane() {
    let tol = dyadic();
    let outer = vec![
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], tol),
        line([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], tol),
    ];
    assert_eq!(error_of(build(outer, vec![], tol)), ConstructError::NoPlane);
}

/// A collinear loop of three lines: also no area.
#[test]
fn a_collinear_loop_has_no_plane() {
    let tol = dyadic();
    let outer = vec![
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], tol),
        line([1.0, 0.0, 0.0], [2.0, 0.0, 0.0], tol),
        line([2.0, 0.0, 0.0], [0.0, 0.0, 0.0], tol),
    ];
    assert_eq!(error_of(build(outer, vec![], tol)), ConstructError::NoPlane);
}

/// The plane is the outer loop's: a flat hole does not give one to a
/// collinear outer.
#[test]
fn holes_do_not_give_a_plane() {
    let tol = dyadic();
    let outer = vec![
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], tol),
        line([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], tol),
    ];
    assert_eq!(
        error_of(build(outer, vec![flat_hole(tol)], tol)),
        ConstructError::NoPlane
    );
}

// ---------------------------------------------------------------------------
// (8) Error order: one case per adjacent pair, each input breaking both rules
// ---------------------------------------------------------------------------

/// Stage order 1: the crease angle before an empty loop.
#[test]
fn the_crease_angle_is_checked_before_empty_loops() {
    let tol = dyadic();
    assert_eq!(
        error_of(Profile::new(vec![], vec![vec![]], 0.0, tol)),
        ConstructError::InvalidCreaseAngle { angle: 0.0 }
    );
}

/// Stage order 2: empty loops before gaps: a gap in the outer, an empty hole.
#[test]
fn empty_loops_come_before_gaps() {
    let tol = dyadic();
    assert_eq!(
        error_of(build(
            gapped_square(0, 0.5, true, tol),
            vec![flat_hole(tol), vec![]],
            tol
        )),
        ConstructError::EmptyLoop {
            which: LoopIndex::Hole(1)
        }
    );
}

/// Stage order 3: gaps before creases: the outer's first spline cannot be cut, and the
/// outer has a gap too (the line's end is a unit from the spline's start).
/// The gap is reported.
#[test]
fn gaps_come_before_crease_errors() {
    let tol = dyadic();
    let outer = vec![
        undefined_tangent([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]),
        line([2.0, 0.0, 0.0], [0.0, 1.0, 0.0], tol),
    ];
    let e = error_of(build(outer, vec![], tol));
    match e {
        ConstructError::Gap {
            which,
            index,
            distance,
        } => {
            assert_eq!((which, index), (LoopIndex::Outer, 1));
            assert!((distance - 1.0).abs() < 1e-12, "{e:?}");
        }
        other => panic!("{other:?}"),
    }
}

/// The gap of a later loop still comes before the crease error of an earlier
/// one: each stage runs over all loops before the next.
#[test]
fn a_gap_in_a_hole_comes_before_a_crease_error_in_the_outer() {
    let tol = dyadic();
    let outer = vec![undefined_tangent(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    )];
    let e = error_of(build(outer, vec![gapped_square(1, 0.5, true, tol)], tol));
    assert_gap(e, LoopIndex::Hole(0), 1, 0.5);
}

/// Stage order 4: creases before the plane: a closed spline out and back with a vanishing
/// derivative has no plane (collinear) and cannot be cut: the cut is reported.
#[test]
fn crease_errors_come_before_no_plane() {
    let tol = dyadic();
    let outer = vec![undefined_tangent(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    )];
    let e = error_of(build(outer, vec![], tol));
    assert!(is_crease_error(&e, LoopIndex::Outer, 0), "{e:?}");
}

/// Stage order 5: the plane before planarity: the outer is out and back (no plane) and a
/// hole is a unit off any plane.
#[test]
fn no_plane_comes_before_not_planar() {
    let tol = dyadic();
    let outer = vec![
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], tol),
        line([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], tol),
    ];
    assert_eq!(
        error_of(build(outer, vec![square(0.25, 0.25, 0.5, 1.0, tol)], tol)),
        ConstructError::NoPlane
    );
}

/// Stage order 6: the outer loop before a hole, within each stage.
#[test]
fn the_outer_comes_before_holes_in_every_stage() {
    let tol = dyadic();
    // Empty loops.
    assert_eq!(
        error_of(build(vec![], vec![vec![]], tol)),
        ConstructError::EmptyLoop {
            which: LoopIndex::Outer
        }
    );
    // Gaps.
    assert_gap(
        error_of(build(
            gapped_square(2, 0.5, true, tol),
            vec![gapped_square(0, 0.5, true, tol)],
            tol,
        )),
        LoopIndex::Outer,
        2,
        0.5,
    );
    // Creases.
    let degenerate = || undefined_tangent([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
    let e = error_of(build(vec![degenerate()], vec![vec![degenerate()]], tol));
    assert!(is_crease_error(&e, LoopIndex::Outer, 0), "{e:?}");
    // Planarity: an outer saddle 0.001 high (over the limit), a hole a unit off.
    match error_of(build(
        warped_square([1e-3, -1e-3, 1e-3, -1e-3]),
        vec![square(0.25, 0.25, 0.5, 1.0, tol)],
        tol,
    )) {
        ConstructError::NotPlanar { which, index, .. } => {
            assert_eq!((which, index), (LoopIndex::Outer, 0));
        }
        other => panic!("{other:?}"),
    }
}

/// Holes are taken in order within a stage: the first of two empty holes, the
/// first of two gapped holes, the first of two non-planar holes.
#[test]
fn lower_holes_come_first() {
    let tol = dyadic();
    assert_eq!(
        error_of(build(flat_outer(tol), vec![vec![], vec![]], tol)),
        ConstructError::EmptyLoop {
            which: LoopIndex::Hole(0)
        }
    );
    assert_gap(
        error_of(build(
            flat_outer(tol),
            vec![
                gapped_square(1, 0.5, true, tol),
                gapped_square(0, 0.5, true, tol),
            ],
            tol,
        )),
        LoopIndex::Hole(0),
        1,
        0.5,
    );
    assert!(matches!(
        error_of(build(
            flat_outer(tol),
            vec![
                square(0.25, 0.25, 0.5, 1.0, tol),
                square(0.25, 0.25, 0.5, 2.0, tol)
            ],
            tol
        )),
        ConstructError::NotPlanar {
            which: LoopIndex::Hole(0),
            index: 0,
            ..
        }
    ));
}

/// The lower caller index comes first within a loop: gaps at curves 1 and 3.
#[test]
fn the_lower_gap_in_a_loop_comes_first() {
    let tol = dyadic();
    // Unit square, the starts of curves 0 and 2 moved half a unit along x:
    // gaps after curve 3 (index 3, the wrap-around) and after curve 1.
    let c = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let curves: Vec<ProfileCurve> = (0..4)
        .map(|j| {
            let mut a = c[j];
            if j == 0 || j == 2 {
                a[0] += 0.5;
            }
            polyline(&[a, c[(j + 1) % 4]])
        })
        .collect();
    assert_gap(
        error_of(build(curves, vec![], tol)),
        LoopIndex::Outer,
        1,
        0.5,
    );
}

/// The lower caller index comes first among crease errors: curve 0 is fine,
/// curves 1 and 2 cannot be cut.
#[test]
fn the_lower_crease_error_in_a_loop_comes_first() {
    let tol = dyadic();
    let outer = vec![
        polyline(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
        undefined_tangent([1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]),
        undefined_tangent([3.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
    ];
    let e = error_of(build(outer, vec![], tol));
    assert!(is_crease_error(&e, LoopIndex::Outer, 1), "{e:?}");
}

/// Stage order 7: a gap in a hole, a non-planar outer: stage-major, so the gap wins.
#[test]
fn a_gap_in_a_hole_comes_before_not_planar_in_the_outer() {
    let tol = dyadic();
    let e = error_of(build(
        warped_square([1e-3, -1e-3, 1e-3, -1e-3]),
        vec![gapped_square(2, 0.5, true, tol)],
        tol,
    ));
    assert_gap(e, LoopIndex::Hole(0), 2, 0.5);
}
