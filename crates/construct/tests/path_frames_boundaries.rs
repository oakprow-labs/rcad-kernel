//! The edges of the frames along a path: the order of the errors, the
//! thresholds with their `<` / `<=` sides, and the corners of the sampling
//! rule (a chord within the linear tolerance, an interval too small to halve,
//! the step limit).

use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange,
    Point3, Side, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, find_creases};
use rcad_construct::{FrameError, FrameRule, INITIAL_STEPS_PER_PIECE, MAX_STEPS, PathFrames};
use std::any::Any;
use std::f64::consts::PI;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn max_diff(a: Vector3, b: Vector3) -> f64 {
    (a.x - b.x)
        .abs()
        .max((a.y - b.y).abs())
        .max((a.z - b.z).abs())
}

fn rmf(start: Vector3) -> FrameRule {
    FrameRule::RotationMinimising { start }
}

fn steps(frames: &PathFrames) -> usize {
    frames.samples().len() - 1
}

/// `(a cos u, a sin u, c u)` on a given domain, with closed-form derivatives.
struct Helix {
    a: f64,
    c: f64,
    domain: ParameterRange,
}

impl Helix {
    fn turns(a: f64, c: f64, turns: f64) -> Self {
        Self {
            a,
            c,
            domain: ParameterRange::new(0.0, turns * 2.0 * PI).unwrap(),
        }
    }

    fn local(&self, u: f64, k: usize) -> Vector3 {
        let (s, co) = u.sin_cos();
        let (a, c) = (self.a, self.c);
        match (k, k % 4) {
            (0, _) => v(a * co, a * s, c * u),
            (1, _) => v(-a * s, a * co, c),
            (_, 1) => v(-a * s, a * co, 0.0),
            (_, 2) => v(-a * co, -a * s, 0.0),
            (_, 3) => v(a * s, -a * co, 0.0),
            _ => v(a * co, a * s, 0.0),
        }
    }
}

impl Curve for Helix {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(p(0.0, 0.0, 0.0) + self.local(u, 0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| self.local(u, k))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let r = 2.0 * (self.a + self.c.abs() * (self.domain.end() + 1.0));
        BoundingBox::from_corners(p(-r, -r, -r), p(r, r, r))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A helix that cannot be evaluated past `limit`.
struct Fragile {
    inner: Helix,
    limit: f64,
}

impl Curve for Fragile {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.inner.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        if u > self.limit {
            self.inner.domain().check(u)?;
            return Err(GeometryError::Overflow);
        }
        self.inner.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        if u > self.limit {
            self.inner.domain().check(u)?;
            return Err(GeometryError::Overflow);
        }
        self.inner.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.inner.bounding_box()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

fn x_line(start: f64, end: f64) -> Line {
    Line::new(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        ParameterRange::new(start, end).unwrap(),
        tol(),
    )
    .unwrap()
}

/// A polyline in the xy plane through `points` (degree 1: every interior
/// knot is a break, and a corner where the direction changes).
fn polyline(points: &[(f64, f64)]) -> NurbsCurve {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        points.iter().map(|&(x, y)| p(x, y, 0.0)).collect(),
        vec![1.0; n],
    )
    .unwrap()
}

fn is_out_of_domain(e: FrameError, u: f64) -> bool {
    match e {
        FrameError::Geometry(GeometryError::ParameterOutOfDomain { parameter, .. }) => {
            parameter.to_bits() == u.to_bits() || (parameter.is_nan() && u.is_nan())
        }
        _ => false,
    }
}

// ---------------------------------------------------------------------------
// The vector of the rule
// ---------------------------------------------------------------------------

#[test]
fn a_rule_vector_that_is_zero_or_not_finite_is_refused() {
    let line = x_line(0.0, 10.0);
    for bad in [
        Vector3::ZERO,
        v(f64::NAN, 0.0, 1.0),
        v(0.0, f64::INFINITY, 1.0),
        v(0.0, 1.0, f64::NEG_INFINITY),
    ] {
        for rule in [rmf(bad), FrameRule::FixedDirection(bad)] {
            assert_eq!(
                PathFrames::new(&line, rule, tol()).err(),
                Some(FrameError::Geometry(GeometryError::InvalidDirection)),
                "{bad:?}"
            );
        }
    }
}

#[test]
fn the_vector_is_checked_before_the_creases() {
    let kinked = polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]);
    for rule in [
        rmf(Vector3::ZERO),
        FrameRule::FixedDirection(v(f64::NAN, 0.0, 0.0)),
    ] {
        assert_eq!(
            PathFrames::new(&kinked, rule, tol()).err(),
            Some(FrameError::Geometry(GeometryError::InvalidDirection))
        );
    }
}

// ---------------------------------------------------------------------------
// Creases
// ---------------------------------------------------------------------------

#[test]
fn a_crease_is_refused_by_every_rule() {
    let kinked = polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]);
    for rule in [
        rmf(v(0.0, 0.0, 1.0)),
        FrameRule::FixedDirection(v(0.0, 0.0, 1.0)),
        FrameRule::Frenet,
    ] {
        match PathFrames::new(&kinked, rule, tol()).err() {
            Some(FrameError::Crease { parameter, angle }) => {
                assert_eq!(parameter, 1.0);
                assert!((angle - PI / 2.0).abs() < 1e-12, "angle {angle}");
            }
            other => panic!("expected a crease, got {other:?}"),
        }
    }
}

#[test]
fn the_lowest_crease_is_the_one_named() {
    let kinked = polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
    match PathFrames::new(&kinked, rmf(v(0.0, 0.0, 1.0)), tol()).err() {
        Some(FrameError::Crease { parameter, .. }) => assert_eq!(parameter, 1.0),
        other => panic!("expected a crease, got {other:?}"),
    }
}

/// A polyline whose one-sided derivatives fail above `limit`, so the angle of
/// any break above it cannot be found.
struct Cracked {
    inner: NurbsCurve,
    limit: f64,
}

impl Curve for Cracked {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.inner.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.inner.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.inner.derivatives(u, order)
    }

    fn derivatives_from(
        &self,
        u: f64,
        order: usize,
        side: Side,
    ) -> Result<CurveDerivatives, GeometryError> {
        if u > self.limit {
            return Err(GeometryError::Overflow);
        }
        self.inner.derivatives_from(u, order, side)
    }

    fn breaks(&self) -> Vec<f64> {
        self.inner.breaks()
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.inner.bounding_box()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

#[test]
fn a_crease_below_a_break_that_fails_is_the_error() {
    // Breaks at 1 (a crease) and 2 (its angle cannot be found): the lowest
    // break decides, so the crease at 1 is named and the break at 2 is never
    // reached.
    let cracked = Cracked {
        inner: polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]),
        limit: 1.5,
    };
    for rule in [
        rmf(v(0.0, 0.0, 1.0)),
        FrameRule::FixedDirection(v(0.0, 0.0, 1.0)),
        FrameRule::Frenet,
    ] {
        match PathFrames::new(&cracked, rule, tol()).err() {
            Some(FrameError::Crease { parameter, .. }) => assert_eq!(parameter, 1.0),
            other => panic!("expected the crease at 1, got {other:?}"),
        }
    }
}

#[test]
fn a_break_that_fails_below_a_crease_is_the_error() {
    // The same breaks, now the one at 1 fails and the one at 2 is a crease.
    let cracked = Cracked {
        inner: polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]),
        limit: 0.5,
    };
    assert_eq!(
        PathFrames::new(&cracked, rmf(v(0.0, 0.0, 1.0)), tol()).err(),
        Some(FrameError::Geometry(GeometryError::Overflow))
    );
}

#[test]
fn a_turn_back_of_180_degrees_is_a_crease() {
    let back = polyline(&[(0.0, 0.0), (1.0, 0.0), (0.0, 0.0)]);
    match PathFrames::new(&back, rmf(v(0.0, 0.0, 1.0)), tol()).err() {
        Some(FrameError::Crease { parameter, angle }) => {
            assert_eq!(parameter, 1.0);
            assert!((angle - PI).abs() < 1e-12, "angle {angle}");
        }
        other => panic!("expected a crease, got {other:?}"),
    }
}

#[test]
fn a_kink_is_a_crease_at_the_angular_tolerance_and_smooth_just_under() {
    // The corner at u = 1 turns the direction by about 1e-9 rad. Ask
    // `find_creases` for the angle it computes, and set the angular tolerance
    // to exactly that: `>=` is a crease, `<` is smooth, as P4-5 decides.
    let curve = polyline(&[(0.0, 0.0), (1.0, 0.0), (2.0, 1.0e-9)]);
    let found = find_creases(&curve, 1.0e-12, tol()).unwrap();
    assert_eq!(found.len(), 1);
    let angle = found[0].angle;
    assert!(angle > 9e-10 && angle < 1.1e-9, "angle {angle}");

    let at = Tolerance::new(1e-5, angle).unwrap();
    assert_eq!(
        PathFrames::new(&curve, rmf(v(0.0, 0.0, 1.0)), at).err(),
        Some(FrameError::Crease {
            parameter: 1.0,
            angle
        })
    );
    let above = Tolerance::new(1e-5, next_up(angle)).unwrap();
    let frames = PathFrames::new(&curve, rmf(v(0.0, 0.0, 1.0)), above).unwrap();
    // The break is a piece boundary, so it is a sample.
    assert!(frames.samples().contains(&1.0));
    // The same for the other rules: smooth at the larger tolerance.
    assert!(PathFrames::new(&curve, FrameRule::FixedDirection(v(0.0, 0.0, 1.0)), above).is_ok());
    assert!(PathFrames::new(&curve, FrameRule::Frenet, above).is_ok());
}

#[test]
fn a_crease_is_reported_before_a_start_along_the_tangent() {
    let kinked = polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]);
    // The start is along the start tangent (1, 0, 0): the crease comes first.
    assert!(matches!(
        PathFrames::new(&kinked, rmf(v(1.0, 0.0, 0.0)), tol()).err(),
        Some(FrameError::Crease { .. })
    ));
}

// ---------------------------------------------------------------------------
// The start along the tangent
// ---------------------------------------------------------------------------

#[test]
fn a_start_along_or_against_the_start_tangent_is_refused() {
    // The domain starts at 2: the error names the parameter of the start.
    let line = x_line(2.0, 12.0);
    for start in [v(1.0, 0.0, 0.0), v(-1.0, 0.0, 0.0), v(5.0, 0.0, 0.0)] {
        assert_eq!(
            PathFrames::new(&line, rmf(start), tol()).err(),
            Some(FrameError::DirectionAlongTangent { parameter: 2.0 }),
            "{start:?}"
        );
    }
}

/// `d` normalised until it is its own normalisation.
fn stable(d: Vector3) -> Vector3 {
    let mut d = d;
    for _ in 0..8 {
        let next = d.normalized().unwrap();
        if next == d {
            return d;
        }
        d = next;
    }
    panic!("normalisation did not settle for {d:?}");
}

#[test]
fn the_start_is_accepted_exactly_at_the_angular_tolerance() {
    let line = x_line(0.0, 10.0);
    let t = v(1.0, 0.0, 0.0);
    let at = |angular: f64| Tolerance::new(1e-5, angular).unwrap();

    // Leaning off T by about 2^-20 rad: `angle < angular` is refused.
    let lean = stable(v(1.0, 2.0f64.powi(-20), 0.0));
    let a = t.cross(lean).length().atan2(t.dot(lean));
    assert!(
        PathFrames::new(&line, rmf(lean), at(a)).is_ok(),
        "exactly at the tolerance"
    );
    assert!(PathFrames::new(&line, rmf(lean), at(next_down(a))).is_ok());
    assert_eq!(
        PathFrames::new(&line, rmf(lean), at(next_up(a))).err(),
        Some(FrameError::DirectionAlongTangent { parameter: 0.0 })
    );

    // And against the tangent: `|angle - pi| < angular`.
    let back = stable(v(-1.0, 2.0f64.powi(-20), 0.0));
    let b = t.cross(back).length().atan2(t.dot(back));
    let gap = (b.abs() - PI).abs();
    assert!(
        PathFrames::new(&line, rmf(back), at(gap)).is_ok(),
        "exactly at the tolerance"
    );
    assert!(PathFrames::new(&line, rmf(back), at(next_down(gap))).is_ok());
    assert_eq!(
        PathFrames::new(&line, rmf(back), at(next_up(gap))).err(),
        Some(FrameError::DirectionAlongTangent { parameter: 0.0 })
    );
}

#[test]
fn a_fixed_direction_along_the_tangent_is_only_seen_where_asked() {
    // No check at construction: the frames are pointwise.
    let line = x_line(0.0, 10.0);
    let frames =
        PathFrames::new(&line, FrameRule::FixedDirection(v(1.0, 0.0, 0.0)), tol()).unwrap();
    for u in [0.0, 3.0, 10.0] {
        assert_eq!(
            frames.frame_at(u),
            Err(FrameError::DirectionAlongTangent { parameter: u })
        );
    }
}

// ---------------------------------------------------------------------------
// frame_at: the parameter, then the rule
// ---------------------------------------------------------------------------

#[test]
fn a_parameter_outside_the_domain_is_refused_whatever_the_rule() {
    let line = x_line(2.0, 12.0);
    let rules = [
        rmf(v(0.0, 1.0, 0.0)),
        FrameRule::FixedDirection(v(0.0, 1.0, 0.0)),
        FrameRule::Frenet,
    ];
    for (i, rule) in rules.into_iter().enumerate() {
        let frames = PathFrames::new(&line, rule, tol()).unwrap();
        for u in [
            1.999999999999,
            next_down(2.0),
            next_up(12.0),
            12.5,
            -1.0,
            f64::INFINITY,
            f64::NAN,
        ] {
            assert!(
                is_out_of_domain(frames.frame_at(u).unwrap_err(), u),
                "rule {i}, u = {u}"
            );
        }
    }
}

#[test]
fn the_parameter_is_checked_before_the_rules_own_error() {
    let line = x_line(0.0, 10.0);
    // Frenet on a line would be NoCurvature; a fixed direction along the line
    // would be DirectionAlongTangent. Outside the domain, neither.
    let frenet = PathFrames::new(&line, FrameRule::Frenet, tol()).unwrap();
    assert!(is_out_of_domain(frenet.frame_at(11.0).unwrap_err(), 11.0));
    let along = PathFrames::new(&line, FrameRule::FixedDirection(v(1.0, 0.0, 0.0)), tol()).unwrap();
    assert!(is_out_of_domain(along.frame_at(-1.0).unwrap_err(), -1.0));
}

#[test]
fn the_ends_of_the_domain_are_inside_it() {
    let line = x_line(2.0, 12.0);
    let frames = PathFrames::new(&line, rmf(v(0.0, 1.0, 0.0)), tol()).unwrap();
    for u in [2.0, 12.0] {
        let f = frames.frame_at(u).unwrap();
        assert_eq!(f.origin(), line.evaluate(u).unwrap());
        assert_eq!(f.z_axis(), v(1.0, 0.0, 0.0));
    }
    assert_eq!(frames.samples().first(), Some(&2.0));
    assert_eq!(frames.samples().last(), Some(&12.0));
}

#[test]
fn a_domain_that_does_not_start_at_zero_is_cut_from_its_own_start() {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    let arc = Circle::new(frame, 2.0, ParameterRange::new(1.0, 3.0).unwrap(), tol()).unwrap();
    let frames = PathFrames::new(&arc, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    let expected: Vec<f64> = vec![
        1.0,
        1.0 + (3.0 - 1.0) * (1.0 / 4.0),
        1.0 + (3.0 - 1.0) * (2.0 / 4.0),
        1.0 + (3.0 - 1.0) * (3.0 / 4.0),
        3.0,
    ];
    assert_eq!(frames.samples(), expected.as_slice());
    // The plane's normal stays the x axis all the way.
    for u in [1.0, 1.7, 3.0] {
        assert!(max_diff(frames.frame_at(u).unwrap().x_axis(), v(0.0, 0.0, 1.0)) < 1e-15);
    }
}

// ---------------------------------------------------------------------------
// Errors met while sampling
// ---------------------------------------------------------------------------

#[test]
fn an_evaluation_failure_while_sampling_is_a_geometry_error() {
    let fragile = Fragile {
        inner: Helix::turns(1.0, 1.0, 0.25),
        limit: 1.0,
    };
    assert_eq!(
        PathFrames::new(&fragile, rmf(v(0.0, 0.0, 1.0)), tol()).err(),
        Some(FrameError::Geometry(GeometryError::Overflow))
    );
}

#[test]
fn the_pointwise_rules_see_a_failure_only_where_asked() {
    let fragile = Fragile {
        inner: Helix::turns(1.0, 1.0, 0.25),
        limit: 1.0,
    };
    for rule in [
        FrameRule::FixedDirection(v(0.0, 0.0, 1.0)),
        FrameRule::Frenet,
    ] {
        let frames = PathFrames::new(&fragile, rule, tol()).unwrap();
        assert!(frames.frame_at(0.5).is_ok());
        assert_eq!(
            frames.frame_at(1.2),
            Err(FrameError::Geometry(GeometryError::Overflow))
        );
    }
}

#[test]
fn a_path_that_needs_more_steps_than_the_limit_is_refused() {
    // About 330 to 510 steps a turn for a = c: a thousand and a half turns
    // needs well over the limit, and the sampling stops as soon as the limit is
    // passed. (The half turn keeps whole turns from lining up with the
    // intervals: see the whole-turns test in path_frames.rs.) Exactly MAX_STEPS
    // steps is accepted, `<=`: a path cut into pieces that each take exactly
    // the initial steps lands on it, see the test below.
    assert_eq!(MAX_STEPS, 262_144);
    let long = Helix::turns(1.0, 1.0, 1000.5);
    assert_eq!(
        PathFrames::new(&long, rmf(v(0.0, 0.0, 1.0)), tol()).err(),
        Some(FrameError::TooManySteps { limit: MAX_STEPS })
    );
}

/// A line on `[0, n]` that reports a break at every integer inside, so each of
/// its `n` pieces is cut into the initial steps and nothing more (it never
/// twists, so every step is accepted).
struct Cut {
    inner: Line,
    n: usize,
}

impl Cut {
    fn new(n: usize) -> Self {
        Self {
            inner: x_line(0.0, n as f64),
            n,
        }
    }
}

impl Curve for Cut {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.inner.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.inner.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.inner.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.inner.bounding_box()
    }

    fn breaks(&self) -> Vec<f64> {
        (1..self.n).map(|k| k as f64).collect()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

#[test]
fn exactly_max_steps_is_accepted_and_one_piece_more_is_refused() {
    // The limit is `<=`: a path of MAX_STEPS steps has frames, and the next
    // piece's steps take it over.
    let n = MAX_STEPS / INITIAL_STEPS_PER_PIECE;
    assert_eq!(n * INITIAL_STEPS_PER_PIECE, MAX_STEPS);
    let at = Cut::new(n);
    let frames = PathFrames::new(&at, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    assert_eq!(steps(&frames), MAX_STEPS);
    let over = Cut::new(n + 1);
    assert_eq!(
        PathFrames::new(&over, rmf(v(0.0, 0.0, 1.0)), tol()).err(),
        Some(FrameError::TooManySteps { limit: MAX_STEPS })
    );
}

#[test]
fn the_limit_is_for_the_rotation_minimising_rule_only() {
    let long = Helix::turns(1.0, 1.0, 1000.5);
    assert!(PathFrames::new(&long, FrameRule::Frenet, tol()).is_ok());
    assert!(PathFrames::new(&long, FrameRule::FixedDirection(v(0.0, 0.0, 1.0)), tol()).is_ok());
}

// ---------------------------------------------------------------------------
// Corners of the sampling rule
// ---------------------------------------------------------------------------

#[test]
fn a_chord_within_the_linear_tolerance_resolves_nothing_smaller() {
    // A small helix of two turns, cut into four half-turn intervals. By the
    // rule an interval is accepted when its chord is `<=` the linear tolerance
    // whatever the twist estimate says. Set the tolerance to the longest of the
    // four chords, computed here the way the rule reads: equality accepts all.
    let helix = Helix::turns(1.0e-3, 1.0e-3, 2.0);
    let (lo, hi) = (helix.domain.start(), helix.domain.end());
    let cuts = [
        lo,
        lo + (hi - lo) * 0.25,
        lo + (hi - lo) * 0.5,
        lo + (hi - lo) * 0.75,
        hi,
    ];
    let longest = cuts
        .windows(2)
        .map(|w| {
            let d = helix.evaluate(w[1]).unwrap() - helix.evaluate(w[0]).unwrap();
            d.length()
        })
        .fold(0.0, f64::max);
    assert!(longest > 3e-3 && longest < 4e-3, "{longest}");

    let at = Tolerance::new(longest, 1e-11).unwrap();
    let frames = PathFrames::new(&helix, rmf(v(0.0, 0.0, 1.0)), at).unwrap();
    assert_eq!(steps(&frames), 4, "chord == tolerance accepts (<=)");

    // One ulp less: the longest interval is not accepted by the chord rule, and
    // its twist is far over STEP_ERROR, so it is halved.
    let under = Tolerance::new(next_down(longest), 1e-11).unwrap();
    let frames = PathFrames::new(&helix, rmf(v(0.0, 0.0, 1.0)), under).unwrap();
    assert!(steps(&frames) > 4, "chord > tolerance does not accept");

    // Far under the chords the full rule runs: many more steps.
    let fine = PathFrames::new(&helix, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    assert!(steps(&fine) > 500, "{}", steps(&fine));
}

#[test]
fn an_interval_too_small_to_halve_is_accepted() {
    // The domain is four adjacent floats wide: every initial interval is one
    // ulp, its midpoint is one of its ends, so it cannot be halved and is
    // accepted whatever the estimate says. The speed is huge so that the chord
    // of one ulp is above the linear tolerance and the other rules do not apply
    // (1.4e11 * 2.2e-16 = 3e-5 > 1e-5).
    let eps = f64::EPSILON;
    let helix = Helix {
        a: 1.0e11,
        c: 1.0e11,
        domain: ParameterRange::new(1.0, 1.0 + 4.0 * eps).unwrap(),
    };
    let frames = PathFrames::new(&helix, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    let expected = [
        1.0,
        1.0 + eps,
        1.0 + 2.0 * eps,
        1.0 + 3.0 * eps,
        1.0 + 4.0 * eps,
    ];
    assert_eq!(frames.samples(), &expected);
    // And frames can be asked for.
    let f = frames.frame_at(1.0 + 2.5 * eps).unwrap();
    assert!((f.z_axis().length() - 1.0).abs() < 1e-15);
}
