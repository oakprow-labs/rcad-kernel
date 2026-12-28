//! `Profile::new` part 2: the area threshold, the orientation of each loop,
//! and the order of the errors of this stage.
//!
//! The area rule is `|A| < perimeter * tol.linear()` refuses, so a loop whose
//! area equals it is accepted (`<`, as `Tolerance::is_zero`).
//!
//! Exactness. Squares are centred on the origin, with half-sides that are
//! powers of two. The frame is then the world's (mean 0, normal +z), the
//! p-curve coordinates are the world's `(x, y)`, and for a half-side `h` each
//! shoelace term `u0 v1 - v0 u1` is `2 h^2`, a product of powers of two: the
//! area `4 h^2` and the perimeter `8 h` (four lengths `2h`, summed without
//! rounding) are exact. The threshold is then crossed by the *tolerance*,
//! whose neighbours `next_down(t)`, `t`, `next_up(t)` are single `f64`s: for
//! the unit square `A = 1` and `P = 4`, and `P * t = 4 t` is a scaling by a
//! power of two, so the comparison `1 < 4 t` is decided by `t` against `1/4`
//! with no rounding anywhere. For the other way, crossing it with the side,
//! the half-side is moved by a relative `2^-20`, far above rounding (about
//! `1e-16`) and far below any other scale, and the case exactly at the
//! threshold has a power-of-two side.

use crate::common;

use common::*;
use geometry::{Circle, Line, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{ConstructError, LoopIndex, Profile, ProfileCurve, ProfileLoop};
use std::f64::consts::{FRAC_PI_4, PI, TAU};

fn dyadic() -> Tolerance {
    Tolerance::new(2f64.powi(-10), 2f64.powi(-30)).unwrap()
}

fn with_linear(t: f64) -> Tolerance {
    Tolerance::new(t, 2f64.powi(-30)).unwrap()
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
fn profile_of(result: Result<Profile, ConstructError>, what: &str) -> Profile {
    match result {
        Ok(profile) => profile,
        Err(e) => panic!("{what}: expected a profile, got {e:?}"),
    }
}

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

/// The corners of the square of half-side `h` centred on the origin, at
/// height `z`, counterclockwise from the lower left.
fn corners(h: f64, z: f64) -> [[f64; 3]; 4] {
    [[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]]
}

/// The square of half-side `h` as four lines, counterclockwise seen from +z.
fn ccw(h: f64, z: f64, tol: Tolerance) -> Vec<ProfileCurve> {
    let c = corners(h, z);
    (0..4).map(|i| line(c[i], c[(i + 1) % 4], tol)).collect()
}

/// The same square, clockwise: curve `i` runs from corner `-i` to corner
/// `-i - 1`, so it starts at the lower left and goes up first.
fn cw(h: f64, z: f64, tol: Tolerance) -> Vec<ProfileCurve> {
    let c = corners(h, z);
    (0..4)
        .map(|i| line(c[(4 - i) % 4], c[(7 - i) % 4], tol))
        .collect()
}

/// The clockwise square as four degree-1 splines.
fn cw_splines(h: f64) -> Vec<ProfileCurve> {
    let c = corners(h, 0.0);
    (0..4)
        .map(|i| {
            let (a, b) = (c[(4 - i) % 4], c[(7 - i) % 4]);
            ProfileCurve::Spline(
                NurbsCurve::new(
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                    vec![p(a[0], a[1], a[2]), p(b[0], b[1], b[2])],
                    vec![1.0, 1.0],
                )
                .unwrap(),
            )
        })
        .collect()
}

fn circle_curve(z_axis: Vector3, radius: f64) -> ProfileCurve {
    let f = frame(p(0.0, 0.0, 0.0), z_axis, v(1.0, 0.0, 0.0));
    ProfileCurve::Circle(
        Circle::new(
            f,
            radius,
            ParameterRange::new(0.0, TAU).unwrap(),
            tolerance(),
        )
        .unwrap(),
    )
}

#[track_caller]
fn assert_area_too_small(e: ConstructError, which: LoopIndex, area: f64, perimeter: f64) {
    match e {
        ConstructError::AreaTooSmall {
            which: w,
            area: a,
            perimeter: pe,
        } => {
            assert_eq!(w, which, "{e:?}");
            assert_eq!(a.abs(), area, "{e:?}");
            assert_eq!(pe, perimeter, "{e:?}");
        }
        other => panic!("expected AreaTooSmall, got {other:?}"),
    }
}

/// The edges of a loop chain end to start, and each p-curve is the world's
/// `(x, y)` of its curve (the frame being the world's in these tests).
#[track_caller]
fn assert_chained(l: &ProfileLoop) {
    let edges = l.edges();
    for (k, edge) in edges.iter().enumerate() {
        let next = &edges[(k + 1) % edges.len()];
        let end = edge.curve().evaluate(edge.curve().domain().end()).unwrap();
        let start = next
            .curve()
            .evaluate(next.curve().domain().start())
            .unwrap();
        assert!(
            (end - start).length() < 1e-12,
            "edge {k}: {end:?} then {start:?}"
        );
        for t in spaced(
            edge.curve().domain().start(),
            edge.curve().domain().end(),
            8,
        ) {
            let q = edge.curve().evaluate(t).unwrap();
            let uv = edge.pcurve().evaluate(t).unwrap();
            assert!(
                (uv.u - q.x).abs() < 1e-12 && (uv.v - q.y).abs() < 1e-12,
                "edge {k} at {t}: {uv:?} vs {q:?}"
            );
        }
    }
}

#[track_caller]
fn start_of(l: &ProfileLoop) -> Point3 {
    let c = l.edges()[0].curve();
    c.evaluate(c.domain().start()).unwrap()
}

// ---------------------------------------------------------------------------
// (9) The area threshold: refused iff |A| < perimeter * tol, equal accepted
// ---------------------------------------------------------------------------

/// The unit square, `A = 1`, `P = 4`; the tolerance crosses `1/4`, where
/// `A = P t`. `t = 1/4` is accepted (the equal case, exactly, as `<` says),
/// `next_up` refuses, `next_down` accepts. Counterclockwise.
#[test]
fn the_outer_area_equal_to_perimeter_times_tolerance_is_accepted() {
    let under = next_down(0.25);
    let over = next_up(0.25);
    for t in [under, 0.25] {
        let profile = profile_of(
            build(ccw(0.5, 0.0, with_linear(t)), vec![], with_linear(t)),
            "A >= P t",
        );
        assert_eq!(profile.outer().area(), 1.0, "t = {t:e}");
    }
    assert_area_too_small(
        error_of(build(
            ccw(0.5, 0.0, with_linear(over)),
            vec![],
            with_linear(over),
        )),
        LoopIndex::Outer,
        1.0,
        4.0,
    );
}

/// The same crossing, clockwise: the refusal is of the same loop, and the
/// accepted ones are reversed (a loop at or just above the threshold still
/// gets its orientation).
#[test]
fn a_clockwise_outer_at_the_threshold_is_accepted_and_reversed() {
    let over = next_up(0.25);
    for t in [next_down(0.25), 0.25] {
        let profile = profile_of(
            build(cw(0.5, 0.0, with_linear(t)), vec![], with_linear(t)),
            "A >= P t",
        );
        assert!(profile.outer().reversed(), "t = {t:e}");
        assert_eq!(profile.outer().area(), 1.0, "t = {t:e}");
    }
    assert_area_too_small(
        error_of(build(
            cw(0.5, 0.0, with_linear(over)),
            vec![],
            with_linear(over),
        )),
        LoopIndex::Outer,
        1.0,
        4.0,
    );
}

/// Crossing the threshold with the side of a square instead, at the tolerance
/// `2^-10`: the half-side `2^-9` (side `s = 4 t`) is exactly at it, `A = 2^-16
/// = P t` with `P = 2^-6`; a side a relative `2^-20` under is refused, over is
/// accepted. (One ulp either way would put the comparison within the rounding
/// of the perimeter's sum, which the rule does not promise to resolve.)
#[test]
fn the_side_that_makes_the_area_equal_perimeter_times_tolerance_is_accepted() {
    let tol = dyadic();
    let s = 4.0 * tol.linear();
    let half = s / 2.0;
    let k = 2f64.powi(-20);

    let at = profile_of(build(ccw(half, 0.0, tol), vec![], tol), "at the threshold");
    assert_eq!(at.outer().area(), 2f64.powi(-16));

    assert!(matches!(
        error_of(build(ccw(half * (1.0 - k), 0.0, tol), vec![], tol)),
        ConstructError::AreaTooSmall {
            which: LoopIndex::Outer,
            ..
        }
    ));
    profile_of(
        build(ccw(half * (1.0 + k), 0.0, tol), vec![], tol),
        "just over",
    );
}

/// The reported area and perimeter of a refusal just under the threshold are
/// the loop's own (a relative `2^-20` under the exact ones), to rounding.
#[test]
fn the_refusal_reports_the_area_and_the_perimeter() {
    let tol = dyadic();
    let half = 2f64.powi(-9) * (1.0 - 2f64.powi(-20));
    match error_of(build(ccw(half, 0.0, tol), vec![], tol)) {
        ConstructError::AreaTooSmall {
            which,
            area,
            perimeter,
        } => {
            assert_eq!(which, LoopIndex::Outer);
            assert_near(area.abs(), 4.0 * half * half, 1e-18, "area");
            assert_near(perimeter, 8.0 * half, 1e-15, "perimeter");
        }
        other => panic!("{other:?}"),
    }
}

/// The same threshold on a hole, reported as `Hole(k)`. The outer is a square
/// of side 4 (A = 16, P = 16: far from its own threshold), the holes are
/// clockwise squares, concentric; the first hole has side 1.5 (A = 2.25,
/// P = 6: accepted up to t = 3/8), the second side 1 (A = 1, P = 4: threshold
/// at 1/4).
#[test]
fn the_same_threshold_on_a_hole_is_named_hole_k() {
    let under = next_down(0.25);
    let over = next_up(0.25);
    for t in [under, 0.25] {
        let tol = with_linear(t);
        let profile = profile_of(
            build(
                ccw(2.0, 0.0, tol),
                vec![cw(0.75, 0.0, tol), cw(0.5, 0.0, tol)],
                tol,
            ),
            "holes at or over the threshold",
        );
        assert_eq!(profile.holes().len(), 2);
        assert_eq!(profile.holes()[0].area(), -2.25);
        assert_eq!(profile.holes()[1].area(), -1.0);
        assert!(!profile.holes()[1].reversed());
    }
    let tol = with_linear(over);
    assert_area_too_small(
        error_of(build(
            ccw(2.0, 0.0, tol),
            vec![cw(0.75, 0.0, tol), cw(0.5, 0.0, tol)],
            tol,
        )),
        LoopIndex::Hole(1),
        1.0,
        4.0,
    );
    // A single hole is Hole(0), whichever way it runs.
    for hole in [ccw(0.5, 0.0, tol), cw(0.5, 0.0, tol)] {
        assert_area_too_small(
            error_of(build(ccw(2.0, 0.0, tol), vec![hole], tol)),
            LoopIndex::Hole(0),
            1.0,
            4.0,
        );
    }
}

/// A hole just above the threshold still gets its orientation: counterclockwise
/// at `t = 1/4` exactly, it is accepted and reversed.
#[test]
fn a_counterclockwise_hole_at_the_threshold_is_reversed() {
    let tol = with_linear(0.25);
    let profile = profile_of(
        build(ccw(2.0, 0.0, tol), vec![ccw(0.5, 0.0, tol)], tol),
        "a hole at the threshold",
    );
    assert!(profile.holes()[0].reversed());
    assert_eq!(profile.holes()[0].area(), -1.0);
}

// ---------------------------------------------------------------------------
// (10) Orientation
// ---------------------------------------------------------------------------

#[test]
fn a_counterclockwise_outer_is_kept() {
    let tol = dyadic();
    let profile = profile_of(build(ccw(0.5, 0.0, tol), vec![], tol), "ccw outer");
    let outer = profile.outer();
    assert!(!outer.reversed());
    assert_eq!(outer.area(), 1.0);
    assert_eq!(outer.sources(), &[0, 1, 2, 3]);
    assert_eq!(start_of(outer), p(-0.5, -0.5, 0.0));
    assert_chained(outer);
}

/// A clockwise outer is reversed: edge order, each curve, each p-curve and
/// the sources. The reversed loop starts where the last curve ended.
#[test]
fn a_clockwise_outer_is_reversed() {
    let tol = dyadic();
    let profile = profile_of(build(cw(0.5, 0.0, tol), vec![], tol), "cw outer");
    let outer = profile.outer();
    assert!(outer.reversed());
    assert_eq!(
        outer.area(),
        1.0,
        "a stored area of the outer is positive, exactly -A"
    );
    assert_eq!(outer.sources(), &[3, 2, 1, 0]);
    // cw's last curve (index 3) runs from the lower right corner to the lower
    // left one; reversed it starts at the lower left corner.
    let s = start_of(outer);
    assert!((s - p(-0.5, -0.5, 0.0)).length() < 1e-15, "{s:?}");
    assert_chained(outer);
    assert_eq!(profile.area(), 1.0);
}

/// A counterclockwise hole is reversed, a clockwise one is not; the sign of
/// its area is negative either way, and the profile's area is the net.
#[test]
fn a_counterclockwise_hole_is_reversed_and_a_clockwise_one_is_not() {
    let tol = dyadic();
    let profile = profile_of(
        build(
            ccw(1.0, 0.0, tol),
            vec![ccw(0.25, 0.0, tol), cw(0.25, 0.0, tol)],
            tol,
        ),
        "two holes",
    );
    assert!(!profile.outer().reversed());
    let (a, b) = (&profile.holes()[0], &profile.holes()[1]);
    assert!(a.reversed());
    assert_eq!(a.sources(), &[3, 2, 1, 0]);
    assert_eq!(a.area(), -0.25);
    assert!(!b.reversed());
    assert_eq!(b.sources(), &[0, 1, 2, 3]);
    assert_eq!(b.area(), -0.25);
    assert_chained(a);
    assert_chained(b);
    // 4 - 0.25 - 0.25, exact.
    assert_eq!(profile.area(), 3.5);
}

/// The reversal of a spline keeps its domain; the loop it makes is still
/// closed and counterclockwise, with the area of the square, to quadrature.
#[test]
fn a_clockwise_spline_outer_is_reversed() {
    let tol = dyadic();
    let profile = profile_of(build(cw_splines(0.5), vec![], tol), "cw splines");
    let outer = profile.outer();
    assert!(outer.reversed());
    assert_eq!(outer.sources(), &[3, 2, 1, 0]);
    assert_near(outer.area(), 1.0, 1e-13, "spline square area");
    assert_chained(outer);
}

/// A clockwise circle, `z` down, is reversed: the same circle with `z` up,
/// whatever the tolerance's default, has area pi.
#[test]
fn a_clockwise_circle_outer_is_reversed_and_a_counterclockwise_one_is_not() {
    let tol = tolerance();
    let down = profile_of(
        build(vec![circle_curve(v(0.0, 0.0, -1.0), 1.0)], vec![], tol),
        "circle seen from below",
    );
    assert!(down.outer().reversed());
    assert_eq!(down.outer().sources(), &[0]);
    assert_near(down.outer().area(), PI, 1e-12, "area");
    assert!(down.outer().area() > 0.0);
    assert_chained(down.outer());

    let up = profile_of(
        build(vec![circle_curve(v(0.0, 0.0, 1.0), 1.0)], vec![], tol),
        "circle seen from above",
    );
    assert!(!up.outer().reversed());
    assert_near(up.outer().area(), PI, 1e-12, "area");
}

/// A counterclockwise circle hole is reversed, a clockwise one is not.
#[test]
fn circle_holes_follow_the_same_rule() {
    let tol = tolerance();
    let outer = || ccw(2.0, 0.0, tol);
    let ccw_hole = profile_of(
        build(
            outer(),
            vec![vec![circle_curve(v(0.0, 0.0, 1.0), 0.5)]],
            tol,
        ),
        "ccw circle hole",
    );
    assert!(ccw_hole.holes()[0].reversed());
    assert_near(ccw_hole.holes()[0].area(), -FRAC_PI_4, 1e-12, "area");

    let cw_hole = profile_of(
        build(
            outer(),
            vec![vec![circle_curve(v(0.0, 0.0, -1.0), 0.5)]],
            tol,
        ),
        "cw circle hole",
    );
    assert!(!cw_hole.holes()[0].reversed());
    assert_near(cw_hole.holes()[0].area(), -FRAC_PI_4, 1e-12, "area");
    assert_near(cw_hole.area(), 16.0 - FRAC_PI_4, 1e-12, "net area");
}

// ---------------------------------------------------------------------------
// (11) Error order of this stage
// ---------------------------------------------------------------------------

/// Planarity before area: the outer is too small (side 0.5 at t = 1/4:
/// A = 1/4 < P t = 1/2) and a hole is a unit off the plane.
#[test]
fn not_planar_comes_before_area_too_small() {
    let tol = with_linear(0.25);
    assert_eq!(
        error_of(build(ccw(0.25, 0.0, tol), vec![ccw(0.25, 1.0, tol)], tol)),
        ConstructError::NotPlanar {
            which: LoopIndex::Hole(0),
            index: 0,
            distance: 1.0
        }
    );
}

/// The outer's area error before a hole's, with both too small.
#[test]
fn the_outer_area_error_comes_before_a_holes() {
    let tol = with_linear(0.25);
    assert_area_too_small(
        error_of(build(ccw(0.25, 0.0, tol), vec![ccw(0.25, 0.0, tol)], tol)),
        LoopIndex::Outer,
        0.25,
        2.0,
    );
}

/// And the lower hole before a higher one; a higher one alone is named.
#[test]
fn lower_holes_come_first_in_the_area_stage() {
    let tol = with_linear(0.25);
    assert_area_too_small(
        error_of(build(
            ccw(2.0, 0.0, tol),
            vec![cw(0.25, 0.0, tol), cw(0.25, 0.0, tol)],
            tol,
        )),
        LoopIndex::Hole(0),
        0.25,
        2.0,
    );
    assert_area_too_small(
        error_of(build(
            ccw(2.0, 0.0, tol),
            vec![cw(0.75, 0.0, tol), cw(0.25, 0.0, tol)],
            tol,
        )),
        LoopIndex::Hole(1),
        0.25,
        2.0,
    );
}
