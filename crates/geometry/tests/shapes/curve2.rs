//! `Curve2` and its implementors, on their own and as p-curves: mapped
//! through a surface, they must trace the matching 3D curve.

use super::{assert_turn_limit, range, tilted_frame};
use numeric::Tolerance;
use rcad_geometry::{
    BoundingBox, Circle, Circle2, Curve, Curve2, CurveDerivatives, Cylinder, Frame, GeometryError,
    Line, Line2, MAX_DERIVATIVE_ORDER, ParameterRange, Plane, Point2, Point3, Surface, Vector2,
    Vector3, Winding,
};
use shape_checks::{ROUNDING, assert_near, check_curve};
use std::f64::consts::{FRAC_PI_2, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;
const ORIGIN: Point2 = Point2::new(0.0, 0.0);

/// Lifts a 2D curve to `z = 0`, so that the checks every `Curve` must pass
/// (domain, derivatives against finite differences, order limits) run on it.
pub(crate) struct Flat<T>(pub(crate) T);

fn lift(v: Vector2) -> Vector3 {
    Vector3::new(v.u, v.v, 0.0)
}

impl<T: Curve2 + 'static> Curve for Flat<T> {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn rcad_geometry::Curve + Send + Sync>, rcad_geometry::GeometryError>
    {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, t: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(t).map(|p| Point3::new(p.u, p.v, 0.0))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let d = self.0.derivatives(t, order)?;
        let point = Point3::new(d.point().u, d.point().v, 0.0);
        assert_eq!((d.get(0), d.get(order + 1)), (None, None));
        CurveDerivatives::from_fn(point, order, |k| lift(d.get(k).unwrap()))
    }

    /// `Curve2` has no box. This one only satisfies the shared check.
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let domain = self.domain();
        let at = |i: u32| self.evaluate(domain.start() + domain.length() * f64::from(i) / 4096.0);
        let end = self.evaluate(domain.end())?;
        (0..4096).try_fold(BoundingBox::from_corners(end, end)?, |b, i| {
            let p = at(i)?;
            Ok(b.union(BoundingBox::from_corners(p, p)?))
        })
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

fn line(origin: Point2, velocity: Vector2, domain: ParameterRange) -> Line2 {
    Line2::new(origin, velocity, domain).unwrap()
}

#[test]
fn line_and_circle_meet_the_curve_contract() {
    let l = line(
        Point2::new(1.0, -2.0),
        Vector2::new(0.5, 3.0),
        range(-4.0, 9.0),
    );
    check_curve(&Flat(l), 3, 0.02);
    for winding in [Winding::CounterClockwise, Winding::Clockwise] {
        for domain in [FULL, range(-4.0, -1.0)] {
            let start = Vector2::new(1.2, -1.6);
            let c = Circle2::new(Point2::new(3.0, 4.0), start, winding, domain).unwrap();
            check_curve(&Flat(c), 5, 0.02);
        }
    }
}

// Normalizing would break the match with the 3D curve's parameter, and has no
// meaning where u is an angle and v a length.
#[test]
fn line_velocity_is_kept_as_given() {
    let l = line(
        Point2::new(1.0, 2.0),
        Vector2::new(3.0, -4.0),
        range(0.0, 2.0),
    );
    assert_eq!(l.evaluate(2.0), Ok(Point2::new(7.0, -6.0)));
    let d = l.derivatives(0.5, 2).unwrap();
    assert_eq!(d.get(1), Some(Vector2::new(3.0, -4.0)));
    assert_eq!(d.get(2), Some(Vector2::new(0.0, 0.0)));
}

// The second start is on neither axis, so each component of the quarter turn
// has to have the right sign.
#[test]
fn circle_starts_at_the_given_radius_and_turns_the_given_way() {
    let centre = Point2::new(3.0, 4.0);
    for (start, left) in [
        (Vector2::new(2.0, 0.0), Vector2::new(0.0, 2.0)),
        (Vector2::new(1.2, -1.6), Vector2::new(1.6, 1.2)),
    ] {
        for (winding, quarter) in [
            (Winding::CounterClockwise, left),
            (Winding::Clockwise, left * -1.0),
        ] {
            let c = Circle2::new(centre, start, winding, FULL).unwrap();
            assert_eq!(c.evaluate(0.0), Ok(centre + start));
            let (actual, expected) = (c.evaluate(FRAC_PI_2).unwrap(), centre + quarter);
            assert!((actual.u - expected.u).abs() < ROUNDING, "{actual:?}");
            assert!((actual.v - expected.v).abs() < ROUNDING, "{actual:?}");
        }
    }
}

#[test]
fn order_is_capped() {
    let l = line(ORIGIN, Vector2::new(1.0, 0.0), range(0.0, 1.0));
    let max = MAX_DERIVATIVE_ORDER;
    assert!(l.derivatives(0.0, max).is_ok());
    for requested in [max + 1, usize::MAX] {
        assert_eq!(
            l.derivatives(0.0, requested),
            Err(GeometryError::UnsupportedDerivativeOrder { requested, max })
        );
    }
}

#[test]
fn rejects_unusable_inputs() {
    let r = range(0.0, 1.0);
    let x = Vector2::new(1.0, 0.0);
    let circle = |centre, start| Circle2::new(centre, start, Winding::Clockwise, r).map(|_| ());
    let line = |origin, velocity| Line2::new(origin, velocity, r).map(|_| ());
    let build: [&dyn Fn(Point2, Vector2) -> Result<(), GeometryError>; 2] = [&circle, &line];
    for build in build {
        assert_eq!(
            build(ORIGIN, Vector2::new(0.0, 0.0)),
            Err(GeometryError::InvalidDirection)
        );
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for (u, v) in [(bad, 0.0), (0.0, bad), (bad, 1.0), (1.0, bad)] {
                let point = build(Point2::new(u, v), x);
                assert_eq!(point, Err(GeometryError::NonFinitePoint));
                let vector = build(ORIGIN, Vector2::new(u, v));
                assert_eq!(vector, Err(GeometryError::InvalidDirection));
            }
        }
        // No tolerance applies: parameter space has no fixed unit of length.
        assert_eq!(build(ORIGIN, Vector2::new(0.0, f64::MIN_POSITIVE)), Ok(()));
    }
}

#[test]
fn circle_covers_at_most_one_turn() {
    assert_turn_limit(|domain| {
        let start = Vector2::new(1.0, 0.0);
        Circle2::new(ORIGIN, start, Winding::CounterClockwise, domain).map(|_| ())
    });
}

/// Checks `S(p(t)) = C(t)` at equal `t` over the whole edge, with the first
/// two derivatives, which must agree by the chain rule.
pub(crate) fn check_pcurve(surface: &dyn Surface, pcurve: &dyn Curve2, curve: &dyn Curve) {
    let tolerance = Tolerance::default();
    let domain = curve.domain();
    assert_eq!(pcurve.domain(), domain);
    for i in 0..=64 {
        let t = if i == 64 {
            domain.end()
        } else {
            domain.start() + domain.length() * f64::from(i) / 64.0
        };
        let p = pcurve.derivatives(t, 2).unwrap();
        let s = surface.derivatives(p.point().u, p.point().v, 2).unwrap();
        let c = curve.derivatives(t, 2).unwrap();
        let gap = (s.point() - c.point()).length();
        assert!(tolerance.is_zero(gap * 100.0), "gap {gap} at {t}");

        let (d1, d2) = (p.get(1).unwrap(), p.get(2).unwrap());
        let s = |i, j| s.get(i, j).unwrap();
        let first = s(1, 0) * d1.u + s(0, 1) * d1.v;
        let second = s(2, 0) * (d1.u * d1.u)
            + s(1, 1) * (2.0 * d1.u * d1.v)
            + s(0, 2) * (d1.v * d1.v)
            + s(1, 0) * d2.u
            + s(0, 1) * d2.v;
        let slack = ROUNDING * (1.0 + c.get(1).unwrap().length());
        assert_near(first, c.get(1).unwrap(), slack, "first");
        assert_near(second, c.get(2).unwrap(), slack, "second");
    }
}

#[test]
fn lines_on_a_plane() {
    let t = Tolerance::default();
    let f = tilted_frame();
    let plane = Plane::new(f, range(-20.0, 20.0), range(-20.0, 20.0), t).unwrap();
    for (du, dv) in [(1.0, 0.0), (0.0, -1.0), (0.6, 0.8)] {
        let domain = range(-2.0, 9.0);
        let pcurve = line(Point2::new(1.0, 2.0), Vector2::new(du, dv), domain);
        let origin = plane.evaluate(1.0, 2.0).unwrap();
        let direction = f.x_axis() * du + f.y_axis() * dv;
        let edge = Line::new(origin, direction, domain, t).unwrap();
        check_pcurve(&plane, &pcurve, &edge);
    }
}

// Cap normals point out of the solid, so the bottom one is flipped and sees
// the same rim running clockwise.
#[test]
fn circles_on_the_caps_of_a_cylinder() {
    let t = Tolerance::default();
    let f = tilted_frame();
    let side = range(-5.0, 5.0);
    let start = Vector2::new(2.0, 0.0);
    let bottom = Frame::new(f.origin(), f.z_axis() * -1.0, f.x_axis(), t).unwrap();
    for (cap, winding) in [(f, Winding::CounterClockwise), (bottom, Winding::Clockwise)] {
        let plane = Plane::new(cap, side, side, t).unwrap();
        for domain in [FULL, range(1.0, 4.0)] {
            let rim = Circle::new(f, 2.0, domain, t).unwrap();
            let pcurve = Circle2::new(ORIGIN, start, winding, domain).unwrap();
            check_pcurve(&plane, &pcurve, &rim);
        }
    }
}

// At ordinary size, and at the largest the default tolerance supports.
#[test]
fn rims_and_both_sides_of_the_seam_on_a_cylinder() {
    let t = Tolerance::default();
    let f = tilted_frame();
    for (radius, height) in [(2.0, 3.0), (5e5, 1e6)] {
        let v_domain = range(0.0, height);
        let cylinder = Cylinder::new(f, radius, FULL, v_domain, t).unwrap();
        for v in [0.0, height] {
            let at = Frame::new(f.origin() + f.z_axis() * v, f.z_axis(), f.x_axis(), t).unwrap();
            let rim = Circle::new(at, radius, FULL, t).unwrap();
            let pcurve = line(Point2::new(0.0, v), Vector2::new(1.0, 0.0), FULL);
            check_pcurve(&cylinder, &pcurve, &rim);
        }
        // One 3D edge, two p-curves a whole turn apart.
        let foot = cylinder.evaluate(0.0, 0.0).unwrap();
        let seam = Line::new(foot, f.z_axis(), v_domain, t).unwrap();
        for u in [0.0, TAU] {
            let pcurve = line(Point2::new(u, 0.0), Vector2::new(0.0, 1.0), v_domain);
            check_pcurve(&cylinder, &pcurve, &seam);
        }
    }
}
