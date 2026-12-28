//! P4-17 part 2: a sweep whose path bends more tightly than the profile's
//! extent on that side is refused, because the surface would fold.
//!
//! The surface's derivative along the path is `|C'| (1 - d . K) T` plus parts
//! square to `T`, where `d` is the placed point's offset from the path and `K`
//! the path's curvature vector, so it vanishes at `d . K = 1`. `extent_ratio`
//! is that `d . K` for the profile point that reaches furthest toward the
//! centre of curvature. Oracles, worked out by hand:
//! - a circular path of radius `R` has `K` of length `1 / R` toward the centre,
//!   so a profile point `e` toward the centre has `d . K = e / R`;
//! - a circle of radius `r` about the path point reaches `r / R` toward the
//!   centre, however its arcs are cut (the curve, not its control polygon).
//!
//! The name `SweepFolds { parameter, extent_ratio }` is provisional (PR #248).

use fit::FitTolerance;
use geometry::{Circle, Frame, Line, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{ConstructError, FrameRule, Sweep, SweepLimits, SweepStop, sweep};
use std::f64::consts::{FRAC_PI_2, PI};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

/// A limit loose enough that only a fold can make a sweep fail.
fn loose() -> SweepLimits {
    SweepLimits::new(FitTolerance::new(1.0e3).unwrap()).with_max_added_sections(0)
}

fn bezier(points: &[Point3]) -> NurbsCurve {
    let n = points.len();
    let mut knots = vec![0.0; n];
    knots.extend(vec![1.0; n]);
    NurbsCurve::new(
        KnotVector::new(n - 1, knots).unwrap(),
        points.to_vec(),
        vec![1.0; n],
    )
    .unwrap()
}

fn rmf() -> FrameRule {
    FrameRule::RotationMinimising {
        start: v(1.0, 0.0, 0.0),
    }
}

fn folds(result: Result<Sweep, ConstructError>) -> (f64, f64) {
    match result {
        Err(ConstructError::SweepFolds {
            parameter,
            extent_ratio,
        }) => (parameter, extent_ratio),
        other => panic!("expected SweepFolds, got {other:?}"),
    }
}

// ---- a pipe: a circle of radius 1 about a circular path of radius R --------

/// A quarter turn about the z axis of radius `big_r`, starting at (R, 0, 0)
/// going toward +y. The profile is a circle of radius 1 about the start, in the
/// xz plane, in three arcs of 120 degrees: its control points reach 2 from the
/// centre, the circle itself 1.
fn pipe(big_r: f64, rule: FrameRule) -> Result<Sweep, ConstructError> {
    let path_frame =
        Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    let path = Circle::new(
        path_frame,
        big_r,
        ParameterRange::new(0.0, FRAC_PI_2).unwrap(),
        tol(),
    )
    .unwrap();
    let profile_frame = Frame::new(
        p(big_r, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        v(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let third = 2.0 * PI / 3.0;
    let profile: Vec<NurbsCurve> = (0..3)
        .map(|k| {
            let domain = ParameterRange::new(k as f64 * third, (k + 1) as f64 * third).unwrap();
            NurbsCurve::from_circle(&Circle::new(profile_frame, 1.0, domain, tol()).unwrap())
                .unwrap()
        })
        .collect();
    sweep(&profile, &path, rule, loose(), tol())
}

#[test]
fn a_pipe_bending_at_one_and_a_half_radii_is_accepted() {
    // The circle reaches 1 / 1.5 = 0.667 of the radius of curvature, though its
    // control polygon reaches 2 (a ratio 1.33 if the polygon were the extent;
    // this test states the curve reading, see the report). Frenet puts the
    // circle's x on the path's normal: the same pipe.
    pipe(1.5, rmf()).unwrap();
    pipe(1.5, FrameRule::Frenet).unwrap();
}

#[test]
fn a_pipe_bending_at_four_fifths_of_its_radius_folds_at_the_start() {
    // The circle's offset toward the centre is 1 and the radius is 0.8:
    // extent_ratio = 1.25, found at the first section.
    for rule in [rmf(), FrameRule::Frenet] {
        let (parameter, extent_ratio) = folds(pipe(0.8, rule));
        assert_eq!(parameter, 0.0, "{rule:?}");
        assert!(
            (extent_ratio - 1.25).abs() <= 1e-9,
            "extent_ratio {extent_ratio}, {rule:?}"
        );
    }
}

// ---- which side the profile reaches toward ---------------------------------

/// The profile, in place at (1, 0, 0): `a` out along x, `h` up. It reaches 3
/// along +x and only 0.4 along -x. Both paths below start at (1, 0, 0).
fn lopsided_profile() -> NurbsCurve {
    let a = [-0.4, 0.5, 1.5, 3.0];
    let h = [0.0, 1.0, -1.0, 0.5];
    let points: Vec<Point3> = (0..4).map(|i| p(1.0 + a[i], 0.0, h[i])).collect();
    bezier(&points)
}

/// A unit circle that curves toward -x at (1, 0, 0), centre the origin.
fn bends_toward_minus_x() -> Circle {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    Circle::new(
        frame,
        1.0,
        ParameterRange::new(0.0, FRAC_PI_2).unwrap(),
        tol(),
    )
    .unwrap()
}

/// A unit circle that curves toward +x at (1, 0, 0), centre (2, 0, 0).
fn bends_toward_plus_x() -> Circle {
    let frame = Frame::new(p(2.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(-1.0, 0.0, 0.0), tol()).unwrap();
    Circle::new(
        frame,
        1.0,
        ParameterRange::new(0.0, FRAC_PI_2).unwrap(),
        tol(),
    )
    .unwrap()
}

#[test]
fn bending_toward_the_short_side_of_an_asymmetric_profile_is_accepted() {
    // Toward -x the profile reaches 0.4 of a radius of curvature 1.
    let profile = lopsided_profile();
    sweep(
        std::slice::from_ref(&profile),
        &bends_toward_minus_x(),
        rmf(),
        loose(),
        tol(),
    )
    .unwrap();
}

#[test]
fn bending_toward_the_long_side_of_the_same_profile_is_refused() {
    // Toward +x the profile reaches 3 at its end point: d . K = 3 * 1.
    let profile = lopsided_profile();
    for rule in [rmf(), FrameRule::Frenet] {
        let (parameter, extent_ratio) = folds(sweep(
            std::slice::from_ref(&profile),
            &bends_toward_plus_x(),
            rule,
            loose(),
            tol(),
        ));
        assert_eq!(parameter, 0.0, "{rule:?}");
        assert!(
            (extent_ratio - 3.0).abs() <= 1e-9,
            "extent_ratio {extent_ratio}, {rule:?}"
        );
    }
}

#[test]
fn a_profile_on_the_outside_of_the_bend_never_folds() {
    // 100 away from the centre of a circle of radius 1: d . K = -100.
    let (path, profile) = (
        bends_toward_minus_x(),
        vec![bezier(&[p(1.0, 0.0, 0.0), p(101.0, 0.0, 0.0)])],
    );
    sweep(&profile, &path, rmf(), loose(), tol()).unwrap();
}

// ---- a straight path never folds -------------------------------------------

#[test]
fn a_straight_path_never_folds_whatever_the_profile_reaches() {
    let profile = bezier(&[
        p(0.0, 0.0, 0.0),
        p(100.0, 50.0, 1.0),
        p(-100.0, 80.0, -1.0),
        p(300.0, -200.0, 0.0),
    ]);
    let line = Line::new(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        ParameterRange::new(0.0, 5.0).unwrap(),
        tol(),
    )
    .unwrap();
    let s = sweep(std::slice::from_ref(&profile), &line, rmf(), loose(), tol()).unwrap();
    assert_eq!(s.section_parameters.len(), 5);
}

// ---- part 1 is unchanged for a path that does not fold ---------------------

fn quarter_circle(radius: f64) -> Circle {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    Circle::new(
        frame,
        radius,
        ParameterRange::new(0.0, FRAC_PI_2).unwrap(),
        tol(),
    )
    .unwrap()
}

fn inward() -> FrameRule {
    FrameRule::RotationMinimising {
        start: v(-1.0, 0.0, 0.0),
    }
}

/// A segment from the start of a circle of the given radius toward the centre.
fn radial(radius: f64, reach: f64) -> Vec<NurbsCurve> {
    vec![bezier(&[p(radius, 0.0, 0.0), p(radius - reach, 0.0, 0.0)])]
}

#[test]
fn a_bend_at_half_the_extent_still_stops_on_the_budget() {
    let limits = SweepLimits::new(FitTolerance::new(1e-9).unwrap()).with_max_added_sections(0);
    match sweep(
        &radial(1.0, 0.5),
        &quarter_circle(1.0),
        inward(),
        limits,
        tol(),
    ) {
        Err(ConstructError::SweepToleranceNotMet {
            reason, sections, ..
        }) => {
            assert_eq!(reason, SweepStop::Budget);
            assert_eq!(sections, 5);
        }
        other => panic!("expected SweepToleranceNotMet, got {other:?}"),
    }
}

#[test]
fn a_fold_is_reported_before_the_tolerance_is_missed() {
    let limits = SweepLimits::new(FitTolerance::new(1e-9).unwrap()).with_max_added_sections(0);
    let (parameter, extent_ratio) = folds(sweep(
        &radial(1.0, 2.0),
        &quarter_circle(1.0),
        inward(),
        limits,
        tol(),
    ));
    assert_eq!(parameter, 0.0);
    assert!((extent_ratio - 2.0).abs() <= 1e-12, "{extent_ratio}");
}

#[test]
fn a_bend_at_half_the_extent_keeps_the_part_one_sections() {
    let s = sweep(
        &radial(1.0, 0.5),
        &quarter_circle(1.0),
        inward(),
        loose(),
        tol(),
    )
    .unwrap();
    let end = FRAC_PI_2;
    let expected = [0.0, end * 0.25, end * 0.5, end * 0.75, end];
    assert_eq!(s.section_parameters, expected);
}

// ---- the error ---------------------------------------------------------------

#[test]
fn the_fold_error_says_where_and_how_much() {
    let text = ConstructError::SweepFolds {
        parameter: 0.375,
        extent_ratio: 1.5,
    }
    .to_string();
    for part in ["0.375", "1.5"] {
        assert!(text.contains(part), "{text}");
    }
}

#[test]
fn the_fold_error_is_a_variant_of_a_growing_enum() {
    let error = ConstructError::SweepFolds {
        parameter: 0.0,
        extent_ratio: 2.0,
    };
    // `ConstructError` is `#[non_exhaustive]`: an outside match needs the last arm.
    let kind = match error {
        ConstructError::SweepFolds { .. } => 0,
        _ => 1,
    };
    assert_eq!(kind, 0);
    assert_eq!(error, error);
}
