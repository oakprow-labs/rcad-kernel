//! A path that turns a long way in one smooth piece is swept: a sweep does not
//! stall while the path or the frame turns more than 60 degrees over the span
//! it would split (`>`), unless the tolerance is at most 256 epsilons of the
//! largest coordinate of its first sections (`<=`).
//!
//! The oracles are the paths' own equations: a helix, and de Casteljau for the
//! cubics. A circle of radius `r` square to a path at its start is `r` from the
//! path at every parameter.

use crate::common::{next_up, p, v};
use fit::FitTolerance;
use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, ParameterRange, Point3,
    RigidTransform, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{
    ConstructError, FrameRule, PathFrames, Sweep, SweepLimits, SweepStop, sweep, sweep_loops,
};
use std::any::Any;
use std::f64::consts::TAU;
use std::sync::Arc;
use std::sync::mpsc;
use std::time::Duration;

fn tol() -> Tolerance {
    Tolerance::default()
}

/// The result of the closure, or a failure if it takes longer than `seconds`.
fn within<T: Send + 'static>(seconds: u64, work: impl FnOnce() -> T + Send + 'static) -> T {
    let (sender, receiver) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = sender.send(work());
    });
    receiver
        .recv_timeout(Duration::from_secs(seconds))
        .expect("the sweep did not finish in time")
}

/// About an axis along z through `centre`, rising `rise` a radian, in one
/// piece.
#[derive(Clone, Copy)]
struct Helix {
    centre: Vector3,
    radius: f64,
    rise: f64,
    domain: ParameterRange,
}

impl Helix {
    /// Radius 10, rising 0.5 a radian.
    fn turns(turns: f64) -> Self {
        Self {
            centre: v(0.0, 0.0, 0.0),
            radius: 10.0,
            rise: 0.5,
            domain: ParameterRange::new(0.0, turns * TAU).unwrap(),
        }
    }

    fn at(&self, u: f64) -> Point3 {
        let (sin, cos) = u.sin_cos();
        p(self.radius * cos, self.radius * sin, self.rise * u) + self.centre
    }
}

impl Curve for Helix {
    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(self.at(u))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let (sin, cos) = u.sin_cos();
        let turning = [[-sin, cos], [-cos, -sin], [sin, -cos], [cos, sin]];
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| {
            let [x, y] = turning[(k - 1) % 4];
            let rise = if k == 1 { self.rise } else { 0.0 };
            v(self.radius * x, self.radius * y, rise)
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let (r, top) = (self.radius, self.rise * self.domain.end());
        BoundingBox::from_corners(p(-r, -r, 0.0) + self.centre, p(r, r, top) + self.centre)
    }

    fn restricted(
        &self,
        _: ParameterRange,
        _: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("a sweep does not split its path")
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, _: &RigidTransform) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("a sweep does not move its path")
    }
}

/// A circle of `radius` square to `path` at its start, about its start.
fn ring(path: &dyn Curve, radius: f64) -> NurbsCurve {
    let start = path.domain().start();
    let along = path.tangent(start, tol()).unwrap();
    let hint = if along.x.abs() < 0.5 {
        v(1.0, 0.0, 0.0)
    } else {
        v(0.0, 1.0, 0.0)
    };
    let frame = Frame::new(path.evaluate(start).unwrap(), along, hint, tol()).unwrap();
    let turn = ParameterRange::new(0.0, TAU).unwrap();
    NurbsCurve::from_circle(&Circle::new(frame, radius, turn, tol()).unwrap()).unwrap()
}

fn limits(tolerance: f64) -> SweepLimits {
    SweepLimits::new(FitTolerance::new(tolerance).unwrap())
}

fn rmf() -> FrameRule {
    FrameRule::RotationMinimising {
        start: v(0.3, 0.5, 0.8),
    }
}

fn upright() -> FrameRule {
    FrameRule::FixedDirection(v(0.0, 0.0, 1.0))
}

/// The one side of `swept` is `radius` from the path, within twice the
/// tolerance, at `steps` values of `v`; `path` takes `v` itself.
fn assert_follows(
    swept: &Sweep,
    radius: f64,
    tolerance: f64,
    steps: u32,
    path: impl Fn(f64) -> Point3,
    what: &str,
) {
    assert!(swept.max_sampled_error <= tolerance, "{what}");
    let side = &swept.loft.pieces()[0].surfaces[0];
    let u_domain = side.u_domain();
    for k in 0..=steps {
        let v = f64::from(k) / f64::from(steps);
        for i in 0..5 {
            let u = u_domain.start() + u_domain.length() * f64::from(i) / 5.0;
            let off = (side.point_at(u, v).unwrap() - path(v)).length();
            assert!(
                (off - radius).abs() <= 2.0 * tolerance,
                "{what}: at {v}, {off} from the path"
            );
        }
    }
}

fn swept_helix(turns: f64, rule: FrameRule, tolerance: f64) {
    follows(Helix::turns(turns), rule, tolerance);
}

fn follows(path: Helix, rule: FrameRule, tolerance: f64) {
    within(300, move || {
        let turns = path.domain.end() / TAU;
        let what = format!("{turns} turns rising {}, {rule:?}, {tolerance}", path.rise);
        let swept = sweep(&[ring(&path, 0.5)], &path, rule, limits(tolerance), tol());
        let swept = swept.unwrap_or_else(|error| panic!("{what}: {error}"));
        let steps = (turns * 64.0).ceil().max(64.0) as u32;
        let at = |v: f64| path.at(v * path.domain.end());
        assert_follows(&swept, 0.5, tolerance, steps, at, &what);
    });
}

#[test]
fn spirals_of_up_to_six_turns_in_one_piece_are_swept_by_every_rule() {
    for turns in [0.01, 0.1, 0.5, 1.0, 2.0, 3.25, 3.5, 4.0, 5.0, 6.0] {
        for rule in [rmf(), upright(), FrameRule::Frenet] {
            swept_helix(turns, rule, 1e-2);
        }
    }
    swept_helix(4.0, rmf(), 1e-4);
}

/// Sixteen, thirty-two and sixty-four turns come back to the same place, and the
/// same frame, at every sample of the first sections.
#[test]
fn spirals_of_up_to_forty_turns_in_one_piece_are_swept() {
    for turns in [10.0, 16.0, 32.0, 40.0] {
        swept_helix(turns, rmf(), 1e-2);
    }
    swept_helix(16.0, upright(), 1e-2);
    swept_helix(64.0, upright(), 1e-1);
}

/// The fixed direction lies across the axis of the spirals.
fn across() -> FrameRule {
    FrameRule::FixedDirection(v(1.0, 0.0, 0.0))
}

fn steep(radius: f64, turns: f64, rise: f64) -> Helix {
    Helix {
        radius,
        rise,
        ..Helix::turns(turns)
    }
}

/// A spiral that rises much faster than it goes round turns its tangent very
/// little. Its Frenet frame, and a fixed direction along the axis, go round
/// once each turn; a rotation-minimising frame, and a fixed direction across
/// the axis, barely turn at all.
#[test]
fn steep_spirals_are_swept_by_every_rule() {
    let cases = [
        (1.0, 4.0, 100.0),
        (1.0, 8.0, 20.0),
        (10.0, 4.0, 100.0),
        (1.0, 3.5, 7.0),
    ];
    for (radius, turns, rise) in cases {
        for rule in [rmf(), across(), upright(), FrameRule::Frenet] {
            follows(steep(radius, turns, rise), rule, 1e-2);
        }
    }
    follows(steep(1.0, 40.0, 50.0), rmf(), 1e-2);
}

/// Sixty-four turns put every sample of the first sections at the same place
/// round the axis, so the path and its frame show no turn there. Only the
/// check between the samples finds that the loft has missed them.
#[test]
fn steep_spirals_that_every_sample_sees_the_same_way_are_swept() {
    for rule in [rmf(), across(), upright(), FrameRule::Frenet] {
        follows(steep(1.0, 64.0, 100.0), rule, 1e-2);
    }
}

#[test]
fn spirals_far_from_the_origin_are_swept() {
    let centre = v(1e5, -7e4, 3e4);
    for path in [Helix::turns(6.0), steep(1.0, 8.0, 20.0)] {
        let path = Helix { centre, ..path };
        for rule in [upright(), FrameRule::Frenet] {
            follows(path, rule, 1e-2);
        }
    }
}

/// De Casteljau.
fn bezier_at(points: [[f64; 3]; 4], u: f64) -> Point3 {
    let mut level = points;
    for last in [3, 2, 1] {
        for k in 0..last {
            for axis in 0..3 {
                level[k][axis] = level[k][axis] * (1.0 - u) + level[k + 1][axis] * u;
            }
        }
    }
    p(level[0][0], level[0][1], level[0][2])
}

/// Each was refused as stalled: a cubic in one span with a bend much tighter
/// than it is long, swept with a tube inside the bend.
#[test]
fn cubics_with_a_tight_bend_are_swept() {
    let flat = |q: [[f64; 2]; 4]| q.map(|[x, y]| [x, y, 0.0]);
    let cases = [
        (
            flat([[0.0, 0.0], [20.0, 0.0], [20.0, 1.0], [10.0, 1.0]]),
            0.0175,
        ),
        (
            flat([[0.0, 0.0], [12.0, 0.0], [12.0, 0.5], [8.0, 0.5]]),
            0.008,
        ),
        (
            flat([[0.0, 0.0], [20.0, 0.0], [20.0, 0.5], [0.0, 0.5]]),
            0.0033,
        ),
        (
            flat([[0.0, 0.0], [10.0, 0.0], [-2.0, 1.0], [8.0, 1.0]]),
            0.032,
        ),
        (
            [
                [
                    3.848_515_813_564_606_7,
                    4.035_760_965_431_866,
                    0.629_811_964_352_169_4,
                ],
                [
                    6.291_780_964_115_206,
                    7.889_842_037_840_749,
                    8.929_720_729_533_425,
                ],
                [
                    8.239_199_339_576_102,
                    8.323_022_020_344_606,
                    7.625_546_201_901_412,
                ],
                [
                    3.048_745_405_176_292_8,
                    2.863_396_710_975_152_4,
                    1.619_579_539_414_582_9,
                ],
            ],
            0.0136,
        ),
        (
            [
                [
                    4.032_294_017_040_03,
                    9.987_730_215_695_677,
                    2.054_743_458_227_190_6,
                ],
                [
                    8.773_573_618_779_198,
                    7.910_282_258_509_969,
                    8.096_152_680_493_31,
                ],
                [
                    7.718_941_475_194_631,
                    8.067_628_299_093_542,
                    3.101_822_500_429_586,
                ],
                [
                    4.799_625_117_574_166,
                    9.419_635_975_675_07,
                    7.668_975_467_554_436,
                ],
            ],
            0.0098,
        ),
    ];
    for (points, radius) in cases {
        within(120, move || {
            let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
            let poles = points.map(|[x, y, z]| p(x, y, z)).to_vec();
            let path = NurbsCurve::new(knots, poles, vec![1.0; 4]).unwrap();
            let rule = if points[0][2] == 0.0 {
                upright()
            } else {
                rmf()
            };
            let what = format!("{points:?}");
            let profile = [ring(&path, radius)];
            let swept = sweep(&profile, &path, rule, limits(1e-3), tol());
            let swept = swept.unwrap_or_else(|error| panic!("{what}: {error}"));
            let at = |v| bezier_at(points, v);
            assert_follows(&swept, radius, 1e-3, 2000, at, &what);
        });
    }
}

/// Along x to 0.3 and from there along `to`, with no break to say so.
struct Kink {
    to: Vector3,
}

impl Curve for Kink {
    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain().check(u)?;
        let past = (u - 0.3).max(0.0);
        Ok(p(u.min(0.3), 0.0, 0.0) + self.to * past)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let first = if u <= 0.3 { v(1.0, 0.0, 0.0) } else { self.to };
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| {
            if k == 1 { first } else { v(0.0, 0.0, 0.0) }
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(p(0.0, 0.0, 0.0), p(2.0, 2.0, 0.0))
    }

    fn restricted(
        &self,
        _: ParameterRange,
        _: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("a sweep does not split its path")
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, _: &RigidTransform) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("a sweep does not move its path")
    }
}

/// The sections at which the sweep of a path that jumps to `(x, y)` stalls.
fn stalls_at(x: f64, y: f64) -> usize {
    within(120, move || {
        let path = Kink { to: v(x, y, 0.0) };
        let error = sweep(&[ring(&path, 0.01)], &path, upright(), limits(1e-4), tol());
        match error.unwrap_err() {
            ConstructError::SweepToleranceNotMet {
                reason: SweepStop::Stalled,
                sections,
                ..
            } => sections,
            other => panic!("{other}"),
        }
    })
}

/// At 60 degrees the jump is not waited for; past it, the span that holds it is
/// halved until its halves are within the linear tolerance, and only then is
/// the sweep given up.
#[test]
fn a_span_that_turns_more_than_60_degrees_is_split_before_a_stall() {
    let (half, rise) = (0.5, 0.75_f64.sqrt());
    let path = Kink {
        to: v(half, rise, 0.0),
    };
    let frames = PathFrames::new(&path, upright(), tol()).unwrap();
    let (a, b) = (frames.frame_at(0.0).unwrap(), frames.frame_at(1.0).unwrap());
    let trace =
        a.x_axis().dot(b.x_axis()) + a.y_axis().dot(b.y_axis()) + a.z_axis().dot(b.z_axis());
    assert_eq!(trace, 2.0, "a turn of exactly 60 degrees");

    let at = stalls_at(half, rise);
    assert_eq!(stalls_at(half + 1e-6, rise), at);
    let past = stalls_at(half - 1e-6, rise);
    assert!(past > at + 5, "{past} and {at}");
}

#[test]
fn a_tolerance_under_rounding_is_refused_at_once_on_a_long_spiral() {
    let error = within(60, || {
        let path = Helix::turns(40.0);
        sweep(&[ring(&path, 0.5)], &path, rmf(), limits(1e-300), tol()).unwrap_err()
    });
    assert!(
        matches!(
            error,
            ConstructError::SweepToleranceNotMet {
                reason: SweepStop::Stalled,
                sections: 10,
                ..
            }
        ),
        "{error}"
    );
}

/// The largest coordinate is taken from the first sections, which a sweep with
/// no sections to add gives back.
#[test]
fn a_tolerance_of_256_epsilons_of_the_largest_coordinate_is_not_waited_for() {
    let path = Helix::turns(4.0);
    let profile = [ring(&path, 0.5)];
    let run = |tolerance: f64, added: usize| {
        let limits = limits(tolerance).with_max_added_sections(added);
        sweep(&profile, &path, rmf(), limits, tol())
    };
    let first = run(1e9, 0).unwrap();
    let sections = first.loft.pieces()[0].sections.iter().flatten();
    let largest = sections
        .flat_map(|section| section.curve.control_points())
        .flat_map(|q| [q.x, q.y, q.z])
        .fold(0.0_f64, |largest, x| largest.max(x.abs()));
    let floor = 256.0 * f64::EPSILON * largest;
    for (tolerance, stop, count) in [
        (floor, SweepStop::Stalled, 10),
        (next_up(floor), SweepStop::Budget, 25),
    ] {
        let error = run(tolerance, 20).unwrap_err();
        assert!(
            matches!(
                error,
                ConstructError::SweepToleranceNotMet { reason, sections, .. }
                    if reason == stop && sections == count
            ),
            "{tolerance:e}: {error}"
        );
    }
}

/// The floor is that of all the loops of a profile. The second ring stands
/// 1000 from the path, across the curvature, where it does not fold it.
#[test]
fn the_rounding_floor_takes_the_coordinates_of_every_loop() {
    let path = Helix::turns(4.0);
    let near = ring(&path, 0.5);
    let along = path.tangent(0.0, tol()).unwrap();
    let out = v(0.0, -along.z, along.y) * 1000.0;
    let points = near.control_points().iter().map(|&q| q + out).collect();
    let far = NurbsCurve::new(near.knots().clone(), points, near.weights().to_vec()).unwrap();
    // Under 256 epsilons of 1000, and over 256 epsilons of 11.
    let tolerance = 256.0 * f64::EPSILON * 100.0;
    let limits = limits(tolerance).with_max_added_sections(20);
    for (loops, stop, count) in [
        (vec![vec![near.clone()], vec![far]], SweepStop::Stalled, 10),
        (vec![vec![near]], SweepStop::Budget, 25),
    ] {
        let error = sweep_loops(&loops, &path, upright(), limits, tol()).unwrap_err();
        assert!(
            matches!(
                error,
                ConstructError::SweepToleranceNotMet { reason, sections, .. }
                    if reason == stop && sections == count
            ),
            "{error}"
        );
    }
}
