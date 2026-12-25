//! The look between the samples that a sweep takes before it is accepted, at
//! the fraction `(3 - sqrt 5) / 2` of every span: the loft may be twice the
//! tolerance off there, and no more (`>` is refused).
//!
//! The oracles are the helix's own equation, and a path that leaves a straight
//! line at that one parameter alone.

use construct::{ConstructError, FrameRule, Sweep, SweepLimits, sweep};
use fit::FitTolerance;
use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, ParameterRange, Point3,
    RigidTransform, Vector3,
};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::any::Any;
use std::f64::consts::TAU;
use std::sync::Arc;

const RADIUS: f64 = 10.0;
/// The rise per radian.
const RISE: f64 = 0.5;
const TUBE: f64 = 0.5;

struct Helix {
    domain: ParameterRange,
}

impl Curve for Helix {
    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        let (sin, cos) = u.sin_cos();
        Ok(Point3::new(RADIUS * cos, RADIUS * sin, RISE * u))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let (sin, cos) = u.sin_cos();
        let turning = [[-sin, cos], [-cos, -sin], [sin, -cos], [cos, sin]];
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| {
            let [x, y] = turning[(k - 1) % 4];
            let rise = if k == 1 { RISE } else { 0.0 };
            Vector3::new(RADIUS * x, RADIUS * y, rise)
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let top = RISE * self.domain.end();
        BoundingBox::from_corners(
            Point3::new(-RADIUS, -RADIUS, 0.0),
            Point3::new(RADIUS, RADIUS, top),
        )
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

/// Sixteen turns in four initial steps: every sample of the error is a whole
/// number of turns from a section, so the frames there are the same and a loft
/// that runs straight up the axis matches all of them.
#[test]
fn a_helix_that_repeats_at_every_sample_is_not_taken_for_a_straight_path() {
    let tolerance = Tolerance::default();
    let domain = ParameterRange::new(0.0, 16.0 * TAU).unwrap();
    let path = Helix { domain };
    let along = path.tangent(0.0, tolerance).unwrap();
    let outward = Vector3::new(1.0, 0.0, 0.0);
    let start = Frame::new(path.evaluate(0.0).unwrap(), along, outward, tolerance).unwrap();
    let turn = ParameterRange::new(0.0, TAU).unwrap();
    let ring = Circle::new(start, TUBE, turn, tolerance).unwrap();
    let ring = NurbsCurve::from_circle(&ring).unwrap();

    let limits = SweepLimits::new(FitTolerance::new(1e-3).unwrap());
    let rule = FrameRule::FixedDirection(Vector3::new(0.0, 0.0, 1.0));
    // Today it is refused: a spiral this long in one piece is not built
    // (docs/enhancements.md). If it ever is, its sides must follow the helix.
    match sweep(&[ring], &path, rule, limits, tolerance) {
        Err(ConstructError::SweepToleranceNotMet { .. }) => {}
        Ok(swept) => {
            let side = &swept.loft.pieces()[0].surfaces[0];
            for k in 0..=1000 {
                let v = f64::from(k) / 1000.0;
                let point = side.point_at(side.u_domain().start(), v).unwrap();
                // The distance to the nearest point of the helix is at most
                // the distance to the point at the same height of the path.
                let t = v * domain.end();
                let off = (point - path.evaluate(t).unwrap()).length();
                assert!((off - TUBE).abs() < 0.1, "v = {v}: {off} from the path");
            }
        }
        Err(other) => panic!("{other}"),
    }
}

/// Straight up the z axis, in four initial spans of 1, but `off[k]` to the side
/// close to the parameter that span `k` is looked at between the samples, and
/// with a bend of radius 0.1 there in span `bent`.
struct Aside {
    off: [f64; 4],
    bent: Option<usize>,
}

impl Aside {
    /// The span whose look between the samples is at `u`.
    fn looked_at(u: f64) -> Option<usize> {
        (0..4).find(|&k| (u - k as f64 - 0.381_966_011_25).abs() < 1e-9)
    }
}

impl Curve for Aside {
    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 4.0).unwrap()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain().check(u)?;
        let x = Self::looked_at(u).map_or(0.0, |k| self.off[k]);
        Ok(Point3::new(x, 0.0, u))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let bend = match Self::looked_at(u) {
            Some(span) if Some(span) == self.bent => 10.0,
            _ => 0.0,
        };
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| match k {
            1 => Vector3::new(0.0, 0.0, 1.0),
            2 => Vector3::new(bend, 0.0, 0.0),
            _ => Vector3::new(0.0, 0.0, 0.0),
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let low = Point3::new(0.0, 0.0, 0.0);
        let far = self.off.into_iter().fold(0.0, f64::max);
        BoundingBox::from_corners(low, Point3::new(far, 0.0, 4.0))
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

fn along(path: &Aside, tolerance: f64, added: usize) -> Result<Sweep, ConstructError> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (up, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let start = Frame::new(origin, up, x, Tolerance::default()).unwrap();
    let turn = ParameterRange::new(0.0, TAU).unwrap();
    let ring = Circle::new(start, TUBE, turn, Tolerance::default()).unwrap();
    let ring = NurbsCurve::from_circle(&ring).unwrap();
    let limits = SweepLimits::new(FitTolerance::new(tolerance).unwrap());
    let limits = limits.with_max_added_sections(added);
    let rule = FrameRule::FixedDirection(x);
    sweep(&[ring], path, rule, limits, Tolerance::default())
}

/// 0.01 aside at the look of the first span.
fn past_the_side(tolerance: f64, added: usize) -> Result<Sweep, ConstructError> {
    let path = Aside {
        off: [0.01, 0.0, 0.0, 0.0],
        bent: None,
    };
    along(&path, tolerance, added)
}

#[test]
fn twice_the_tolerance_between_the_samples_passes_and_more_is_split() {
    let Err(ConstructError::SweepToleranceNotMet { achieved, .. }) = past_the_side(1e-6, 0) else {
        panic!("0.01 off is far more than twice 1e-6");
    };
    assert!((achieved - 0.01).abs() < 1e-12, "{achieved}");

    for tolerance in [achieved / 2.0, (achieved / 2.0).next_up()] {
        let swept = past_the_side(tolerance, 0).unwrap();
        assert_eq!(swept.section_parameters.len(), 5);
        // The error reported is that of the samples.
        assert!(swept.max_sampled_error < 1e-12);
    }
    let under = (achieved / 2.0).next_down();
    let error = past_the_side(under, 0).unwrap_err();
    assert!(
        matches!(
            error,
            ConstructError::SweepToleranceNotMet { achieved: got, .. } if got == achieved
        ),
        "{error}"
    );
    // The span is split, and no parameter that is then looked at is aside.
    let swept = past_the_side(under, usize::MAX).unwrap();
    assert_eq!(swept.section_parameters, [0.0, 0.5, 1.0, 2.0, 3.0, 4.0]);
}

#[test]
fn every_span_is_looked_at_and_the_largest_error_counts() {
    for (off, largest) in [
        ([0.0, 0.0, 0.01, 0.0], 0.01),
        ([0.0, 0.0, 0.0, 0.01], 0.01),
        ([0.02, 0.0, 0.01, 0.0], 0.02),
        ([0.01, 0.0, 0.02, 0.0], 0.02),
    ] {
        let path = Aside { off, bent: None };
        let error = along(&path, 1e-6, 0).unwrap_err();
        assert!(
            matches!(
                error,
                ConstructError::SweepToleranceNotMet { achieved, .. }
                    if (achieved - largest).abs() < 1e-12
            ),
            "{off:?}: {error}"
        );
    }
}

/// The path is straight at every section and sample, so only the look between
/// them sees the bend, which the tube of 0.5 reaches five times over.
#[test]
fn a_fold_seen_only_between_the_samples_is_refused() {
    for span in 0..4 {
        let path = Aside {
            off: [0.0; 4],
            bent: Some(span),
        };
        let error = along(&path, 1e-6, 0).unwrap_err();
        assert!(
            matches!(
                error,
                ConstructError::SweepFolds { parameter, extent_ratio }
                    if Aside::looked_at(parameter) == Some(span)
                        && (extent_ratio - 5.0).abs() < 1e-9
            ),
            "{span}: {error}"
        );
    }
}
