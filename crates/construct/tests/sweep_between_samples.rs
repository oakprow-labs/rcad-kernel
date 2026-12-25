//! A path that returns to the same place between every sample of the error.
//!
//! The oracle is the helix's own equation: every point of a tube of radius `r`
//! about it is `r` from the path, in the plane square to it.

use construct::{ConstructError, FrameRule, SweepLimits, sweep};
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
