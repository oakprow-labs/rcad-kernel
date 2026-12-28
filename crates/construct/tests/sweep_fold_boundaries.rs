//! P4-17 part 2, boundaries of the fold check.
//!
//! The profile is a segment toward the centre of a circular path of radius `R`
//! by `e`, so `extent_ratio = e / R` at every section and sample.
//!
//! - A ratio a billionth under 1 is accepted and a billionth over is refused.
//!   A ratio of exactly 1 is refused (owner decision: the surface derivative
//!   vanishes there, a degenerate surface), so the refusal is `>= 1`.
//! - Where a fold is reported: the lowest parameter first, sections before
//!   samples, and the order against a frame error.
//!
//! The name `SweepFolds { parameter, extent_ratio }` is provisional (PR #248).

use fit::FitTolerance;
use geometry::{Circle, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{ConstructError, FrameError, FrameRule, Sweep, SweepLimits, sweep};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn segment(a: [f64; 3], b: [f64; 3]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![p(a[0], a[1], a[2]), p(b[0], b[1], b[2])],
        vec![1.0, 1.0],
    )
    .unwrap()
}

/// A loose limit: a fold is what these tests are about, never the error.
fn loose() -> SweepLimits {
    SweepLimits::new(FitTolerance::new(1.0e3).unwrap()).with_max_added_sections(0)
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

/// The rotation-minimising rule with `x` toward the centre at the start.
fn inward() -> FrameRule {
    FrameRule::RotationMinimising {
        start: v(-1.0, 0.0, 0.0),
    }
}

/// A circle about the origin over `[0, 1]` radians, and a segment from its start
/// (`radius`, 0, 0) toward the centre by `reach`.
fn round_trip(radius: f64, reach: f64) -> Result<Sweep, ConstructError> {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    let path = Circle::new(frame, radius, ParameterRange::new(0.0, 1.0).unwrap(), tol()).unwrap();
    let profile = vec![segment([radius, 0.0, 0.0], [radius - reach, 0.0, 0.0])];
    sweep(&profile, &path, inward(), loose(), tol())
}

// ---- the threshold, a billionth either side ---------------------------------

#[test]
fn a_radius_a_billionth_over_the_reach_is_accepted() {
    // extent_ratio = 1 / (1 + 1e-9), under 1 by far more than rounding.
    round_trip(1.0 + 1.0e-9, 1.0).unwrap();
}

#[test]
fn a_radius_a_billionth_under_the_reach_folds_at_the_start() {
    let radius = 1.0 - 1.0e-9;
    let (parameter, extent_ratio) = folds(round_trip(radius, 1.0));
    assert_eq!(parameter, 0.0);
    assert!(extent_ratio > 1.0, "extent_ratio {extent_ratio}");
    assert!(
        (extent_ratio - 1.0 / radius).abs() <= 1.0e-12,
        "extent_ratio {extent_ratio}"
    );
}

#[test]
fn the_two_sides_hold_at_other_scales() {
    // The ratio is dimensionless: the same bend at a thousandth and at a
    // thousand times the size.
    for scale in [1.0e-3, 1.0, 1.0e3] {
        round_trip(scale * (1.0 + 1.0e-6), scale).unwrap();
        let (parameter, extent_ratio) = folds(round_trip(scale * (1.0 - 1.0e-6), scale));
        assert_eq!(parameter, 0.0, "scale {scale}");
        assert!(extent_ratio > 1.0, "scale {scale}: {extent_ratio}");
    }
}

#[test]
fn a_reach_far_under_the_radius_and_far_over_it_are_the_two_sides() {
    round_trip(2.0, 1.0).unwrap();
    let (parameter, extent_ratio) = folds(round_trip(1.0, 2.0));
    assert_eq!(parameter, 0.0);
    assert!(
        (extent_ratio - 2.0).abs() <= 1.0e-12,
        "extent_ratio {extent_ratio}"
    );
}

#[test]
fn a_radius_exactly_the_reach_is_refused() {
    // Powers of two keep the ratio exact: extent_ratio = reach / radius = 1.
    for reach in [0.5, 1.0, 2.0, 4.0] {
        let (parameter, extent_ratio) = folds(round_trip(reach, reach));
        assert_eq!(parameter, 0.0, "reach {reach}");
        assert_eq!(extent_ratio, 1.0, "reach {reach}");
    }
}

// ---- where a fold is reported ----------------------------------------------

/// A line along +y from `(1, -1, 0)` to `(1, 0, 0)`, then the quarter circle of
/// radius 1 about the origin from `(1, 0, 0)` to `(0, 1, 0)`: a degree 2
/// rational curve on `[0, 2]` with a break at 1, continuous in the tangent.
fn straight_then_arc() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![
            p(1.0, -1.0, 0.0),
            p(1.0, -0.5, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, 0.0),
        ],
        vec![1.0, 1.0, 1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
    )
    .unwrap()
}

#[test]
fn a_path_that_is_straight_then_bends_folds_where_it_starts_to_bend() {
    // Straight (ratio 0) up to the break at 1, then the arc of curvature 1; the
    // profile reaches 1.5 toward its centre, so the ratio is 1.5 from the break
    // on. The curvature AT the break is the arc's or the line's (0) depending
    // on the side the implementation reads; the docs do not fix it, so the
    // first fold is at the break or at the first parameter after it (1.125,
    // the first sample), never before the break.
    let path = straight_then_arc();
    let profile = vec![segment([1.0, -1.0, 0.0], [-0.5, -1.0, 0.0])];
    let (parameter, extent_ratio) = folds(sweep(&profile, &path, inward(), loose(), tol()));
    assert!((1.0..=1.125).contains(&parameter), "parameter {parameter}");
    assert!(
        (extent_ratio - 1.5).abs() <= 1.0e-9,
        "extent_ratio {extent_ratio}"
    );
}

#[test]
fn the_same_path_is_accepted_when_the_reach_is_under_the_radius() {
    let path = straight_then_arc();
    let profile = vec![segment([1.0, -1.0, 0.0], [0.5, -1.0, 0.0])];
    sweep(&profile, &path, inward(), loose(), tol()).unwrap();
}

/// The parabola `(t, (t + 0.75)^2)` on `[-1, 1]` as a quadratic Bezier. Its
/// curvature is `2 / (1 + 4 (t + 0.75)^2)^(3/2)`, toward +y, at its largest, 2,
/// at `t = -0.75`.
fn shifted_parabola() -> NurbsCurve {
    // With s = (t + 1) / 2: x = 2 s - 1 and y = (2 s - 0.25)^2.
    let y = |s: f64| (2.0 * s - 0.25) * (2.0 * s - 0.25);
    // A quadratic through y(0), the control value c1 with
    // y(0.5) = (y0 + 2 c1 + y2) / 4.
    let (y0, y2) = (y(0.0), y(1.0));
    let c1 = (4.0 * y(0.5) - y0 - y2) / 2.0;
    NurbsCurve::new(
        KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![p(-1.0, y0, 0.0), p(0.0, c1, 0.0), p(1.0, y2, 0.0)],
        vec![1.0; 3],
    )
    .unwrap()
}

#[test]
fn a_bend_that_peaks_between_the_sections_is_found_at_a_sample() {
    // The sections are -1, -0.5, 0, 0.5, 1, so the peak at -0.75 is the middle
    // sample of the first span (samples -0.875, -0.75, -0.625). A segment of
    // length 0.52 along the principal normal at the start has
    // extent_ratio = 0.52 * kappa(t): 0.74 at the sections -1 and -0.5, 0.9495
    // at -0.875, 1.04 at -0.75. The planar path's rotation-minimising frame
    // keeps the segment on the normal. Python:
    // `[0.52*2/(1+4*(t+.75)**2)**1.5 for t in (-1,-.875,-.75,-.5)]`.
    let path = shifted_parabola();
    let slope = -2.0 * 0.25;
    let norm = (1.0_f64 + slope * slope).sqrt();
    let normal = [-slope / norm, 1.0 / norm];
    let start = [-1.0, (0.25_f64).powi(2)];
    let profile = vec![segment(
        [start[0], start[1], 0.0],
        [
            start[0] + 0.52 * normal[0],
            start[1] + 0.52 * normal[1],
            0.0,
        ],
    )];
    let rule = FrameRule::RotationMinimising {
        start: v(normal[0], normal[1], 0.0),
    };
    let (parameter, extent_ratio) = folds(sweep(&profile, &path, rule, loose(), tol()));
    assert_eq!(parameter, -0.75);
    let expected = 0.52 * 2.0;
    assert!(
        (extent_ratio - expected).abs() <= 1.0e-8,
        "extent_ratio {extent_ratio}, expected {expected}"
    );
}

#[test]
fn the_same_bend_with_a_shorter_reach_is_accepted() {
    // 0.49 * 2 = 0.98 at the peak.
    let path = shifted_parabola();
    let slope = -2.0 * 0.25;
    let norm = (1.0_f64 + slope * slope).sqrt();
    let normal = [-slope / norm, 1.0 / norm];
    let start = [-1.0, (0.25_f64).powi(2)];
    let profile = vec![segment(
        [start[0], start[1], 0.0],
        [
            start[0] + 0.49 * normal[0],
            start[1] + 0.49 * normal[1],
            0.0,
        ],
    )];
    let rule = FrameRule::RotationMinimising {
        start: v(normal[0], normal[1], 0.0),
    };
    sweep(&profile, &path, rule, loose(), tol()).unwrap();
}

// ---- fold against frame errors ---------------------------------------------

/// `x = (t - c)^2`, `y = t` as a quadratic Bezier on `[0, 1]`. Its tangent is
/// along y exactly at `t = c`, where the curvature is 2. `c` is a binary
/// fraction, so the coefficients are exact.
fn bent_toward_x(c: f64) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            p(c * c, 0.0, 0.0),
            p(c * c - c, 0.5, 0.0),
            p((1.0 - c) * (1.0 - c), 1.0, 0.0),
        ],
        vec![1.0; 3],
    )
    .unwrap()
}

/// A segment from the start of `bent_toward_x(c)` of length `reach` along the
/// principal normal there.
fn reach_along_normal(c: f64, reach: f64) -> Vec<NurbsCurve> {
    let (dx, dy) = (2.0 * c, 4.0 * c * c);
    let length = dx.hypot(dy);
    vec![segment(
        [c * c, 0.0, 0.0],
        [c * c + reach * dx / length, reach * dy / length, 0.0],
    )]
}

#[test]
fn a_frame_error_at_a_section_is_still_reported_when_no_fold_comes_first() {
    // c = 0.25 is a section. At t = 0 the ratio is 0.5 * 2 / 1.25^1.5 = 0.7155,
    // under 1, so nothing folds before the section at 0.25, where the frame
    // does not exist (the tangent is along the fixed direction).
    let c = 0.25;
    let result = sweep(
        &reach_along_normal(c, 0.5),
        &bent_toward_x(c),
        FrameRule::FixedDirection(v(0.0, 1.0, 0.0)),
        loose(),
        tol(),
    );
    match result {
        Err(ConstructError::Frame(FrameError::DirectionAlongTangent { parameter })) => {
            assert_eq!(parameter, 0.25)
        }
        other => panic!("expected Frame(DirectionAlongTangent) at 0.25, got {other:?}"),
    }
}

#[test]
fn a_fold_at_a_section_comes_before_a_frame_error_at_a_later_sample() {
    // c = 5/16 is the first sample after the section 0.25. At t = 0 the ratio is
    // 1 * 2 / (1 + 0.625^2)^1.5 = 1.2196, a fold at the first section. The frame
    // error at the sample 0.3125 comes after the sections are all placed.
    let c = 0.3125;
    let result = sweep(
        &reach_along_normal(c, 1.0),
        &bent_toward_x(c),
        FrameRule::FixedDirection(v(0.0, 1.0, 0.0)),
        loose(),
        tol(),
    );
    let (parameter, extent_ratio) = folds(result);
    assert_eq!(parameter, 0.0);
    let expected = 2.0 / (1.0_f64 + 0.625 * 0.625).powf(1.5);
    assert!(
        (extent_ratio - expected).abs() <= 1.0e-9,
        "extent_ratio {extent_ratio}, expected {expected}"
    );
}
