//! `closed_form_pcurve` on planes and cylinders. The oracle is the one the
//! plan names: the surface at the p-curve equals the curve at many
//! parameters, each side evaluated by its own code.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Ellipse, Ellipse2, Frame, Line, Line2,
    ParameterRange, Plane, Point3, Surface, Vector2, Vector3, Winding, closed_form_pcurve,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

type Pcurve = Arc<dyn Curve2 + Send + Sync>;

const SAMPLES: u32 = 64;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        Tolerance::default(),
    )
    .unwrap()
}

/// A frame aligned with no model axis, away from the origin.
fn tilted() -> Frame {
    frame([10.0, -20.0, 30.0], [1.0, 2.0, 3.0], [1.0, 0.0, 0.0])
}

/// `f`'s frame turned by `angle` about its own z axis and moved to `origin`
/// in its own coordinates.
fn turned(f: &Frame, angle: f64, origin: [f64; 3]) -> Frame {
    let (sin, cos) = angle.sin_cos();
    let at = f.origin() + f.x_axis() * origin[0] + f.y_axis() * origin[1] + f.z_axis() * origin[2];
    let x = f.x_axis() * cos + f.y_axis() * sin;
    Frame::new(at, f.z_axis(), x, Tolerance::default()).unwrap()
}

/// `f` with its z axis reversed, keeping its x axis.
fn flipped(f: &Frame) -> Frame {
    Frame::new(
        f.origin(),
        f.z_axis() * -1.0,
        f.x_axis(),
        Tolerance::default(),
    )
    .unwrap()
}

fn plane(f: Frame) -> Plane {
    Plane::new(f, range(-1e3, 1e3), range(-1e3, 1e3), Tolerance::default()).unwrap()
}

fn pcurve(curve: &dyn Curve, surface: &dyn Surface) -> Pcurve {
    closed_form_pcurve(curve, surface, Tolerance::default()).expect("a closed form")
}

fn parameters(domain: ParameterRange) -> impl Iterator<Item = f64> {
    let (a, b) = (domain.start(), domain.end());
    (0..=SAMPLES).map(move |i| {
        let s = f64::from(i) / f64::from(SAMPLES);
        if i == SAMPLES { b } else { a + (b - a) * s }
    })
}

/// The p-curve shares the curve's domain, and the surface at it is the curve
/// at every sampled parameter, to `limit`.
fn assert_on_surface(curve: &dyn Curve, surface: &dyn Surface, p: &dyn Curve2, limit: f64) {
    assert_eq!(p.domain(), curve.domain());
    for t in parameters(curve.domain()) {
        let uv = p.evaluate(t).unwrap();
        let on_surface = surface.evaluate(uv.u, uv.v).unwrap();
        let on_curve = curve.evaluate(t).unwrap();
        let gap = (on_surface - on_curve).length();
        assert!(gap <= limit, "t = {t}: {on_surface:?} vs {on_curve:?}");
    }
}

fn as_line(p: &Pcurve) -> &Line2 {
    p.as_any().downcast_ref::<Line2>().expect("a Line2")
}

/// A cylinder about `f` whose `u` domain is exactly the range the line `p`
/// covers, and whose `v` domain is wide.
fn cylinder_round(f: Frame, radius: f64, p: &Line2, domain: ParameterRange) -> Cylinder {
    let (a, b) = (
        p.evaluate(domain.start()).unwrap().u,
        p.evaluate(domain.end()).unwrap().u,
    );
    let u = if a < b { range(a, b) } else { range(b, a) };
    Cylinder::new(f, radius, u, range(-1e3, 1e3), Tolerance::default()).unwrap()
}

#[test]
fn a_line_on_a_plane_is_a_line2() {
    let surface = plane(tilted());
    let f = surface.frame();
    for (along, across) in [(1.0, 0.0), (0.3, -0.7), (-2.0, 5.0)] {
        let origin = f.origin() + f.x_axis() * 4.0 - f.y_axis() * 9.0;
        let direction = f.x_axis() * along + f.y_axis() * across;
        let line = Line::new(origin, direction, range(-3.0, 7.0), Tolerance::default()).unwrap();
        let p = pcurve(&line, &surface);
        as_line(&p);
        assert_on_surface(&line, &surface, p.as_ref(), 1e-12 * 50.0);
    }
}

#[test]
fn a_circle_on_a_plane_is_a_circle2_turning_as_its_axis_faces() {
    let surface = plane(tilted());
    for (angle, winding) in [
        (0.0, Winding::CounterClockwise),
        (0.7, Winding::CounterClockwise),
        (-2.5, Winding::Clockwise),
    ] {
        let on = turned(surface.frame(), angle, [3.0, -4.0, 0.0]);
        let f = match winding {
            Winding::CounterClockwise => on,
            Winding::Clockwise => flipped(&on),
        };
        for domain in [ParameterRange::FULL_TURN, range(-1.0, 2.0), range(-PI, PI)] {
            let circle = Circle::new(f, 2.5, domain, Tolerance::default()).unwrap();
            let p = pcurve(&circle, &surface);
            let c = p.as_any().downcast_ref::<Circle2>().expect("a Circle2");
            assert_eq!(c.winding(), winding);
            assert_on_surface(&circle, &surface, p.as_ref(), 1e-12 * 50.0);
        }
    }
}

#[test]
fn an_ellipse_on_a_plane_is_an_ellipse2_even_with_equal_radii() {
    let surface = plane(tilted());
    for (angle, radii) in [(0.0, (3.0, 1.0)), (1.2, (1.0, 4.0)), (-0.4, (2.0, 2.0))] {
        let on = turned(surface.frame(), angle, [-5.0, 1.0, 0.0]);
        for f in [on, flipped(&on)] {
            let ellipse =
                Ellipse::new(f, radii.0, radii.1, range(-2.0, 3.5), Tolerance::default()).unwrap();
            let p = pcurve(&ellipse, &surface);
            p.as_any().downcast_ref::<Ellipse2>().expect("an Ellipse2");
            assert_on_surface(&ellipse, &surface, p.as_ref(), 1e-12 * 50.0);
        }
    }
}

#[test]
fn a_ruling_of_a_cylinder_is_a_line2_along_v() {
    let axis = tilted();
    let radius = 1.5;
    for angle in [0.0, 1.0, FRAC_PI_2, -2.0, PI - 1e-9] {
        let (sin, cos) = angle.sin_cos();
        let origin = axis.origin()
            + (axis.x_axis() * cos + axis.y_axis() * sin) * radius
            + axis.z_axis() * 2.0;
        for rise in [1.0, -1.0] {
            let line = Line::new(
                origin,
                axis.z_axis() * rise,
                range(-4.0, 6.0),
                Tolerance::default(),
            )
            .unwrap();
            let surface = Cylinder::new(
                axis,
                radius,
                range(-PI, PI),
                range(-1e3, 1e3),
                Tolerance::default(),
            )
            .unwrap();
            let p = pcurve(&line, &surface);
            let l = as_line(&p);
            assert_eq!(l.velocity().u, 0.0);
            assert!((l.velocity().v - rise).abs() <= 1e-15);
            assert!((l.origin().u - angle).abs() <= 1e-13, "{angle}");
            assert_on_surface(&line, &surface, p.as_ref(), 1e-12 * 50.0);
        }
    }
}

#[test]
fn a_circle_about_a_cylinder_s_axis_is_a_line2_along_u() {
    let axis = tilted();
    let radius = 2.0;
    for angle in [0.0, 0.4, -1.9, 3.0] {
        let section = turned(&axis, angle, [0.0, 0.0, 5.0]);
        for (f, turn) in [(section, 1.0), (flipped(&section), -1.0)] {
            for domain in [ParameterRange::FULL_TURN, range(-1.0, 2.0), range(1.5, 4.0)] {
                let circle = Circle::new(f, radius, domain, Tolerance::default()).unwrap();
                let surface = Cylinder::new(
                    axis,
                    radius,
                    range(-PI, PI),
                    range(-1e3, 1e3),
                    Tolerance::default(),
                )
                .unwrap();
                let p = pcurve(&circle, &surface);
                let l = *as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(turn, 0.0));
                let surface = cylinder_round(axis, radius, &l, domain);
                assert_on_surface(&circle, &surface, p.as_ref(), 1e-12 * 50.0);
            }
        }
    }
}

/// The start angle of a circle's p-curve on a cylinder is on a grid of
/// 2^-47 rad, so a closed circle's p-curve spans exactly one turn, and a
/// cylinder whose `u` domain is that turn holds both its ends.
#[test]
fn a_closed_circle_on_a_cylinder_spans_exactly_one_turn() {
    let axis = frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let grid = 2f64.powi(47);
    for k in 0..200 {
        let angle = f64::from(k) * 0.031 - 3.1;
        let section = turned(&axis, angle, [0.0, 0.0, -1.0]);
        for (f, turn) in [(section, 1.0), (flipped(&section), -1.0)] {
            for start in [0.0, 0.25, -1.5, 2.0] {
                let domain = range(start, start + TAU);
                let circle = Circle::new(f, 3.0, domain, Tolerance::default()).unwrap();
                let wide = Cylinder::new(
                    axis,
                    3.0,
                    range(-PI, PI),
                    range(-10.0, 10.0),
                    Tolerance::default(),
                )
                .unwrap();
                let p = pcurve(&circle, &wide);
                let l = as_line(&p);
                let u0 = l.origin().u;
                assert_eq!((u0 * grid).fract(), 0.0, "{angle}");
                assert!((u0 - angle).abs() <= 1e-13, "{angle}");
                let (a, b) = (
                    l.evaluate(domain.start()).unwrap().u,
                    l.evaluate(domain.end()).unwrap().u,
                );
                assert_eq!(b - a, turn * TAU, "{angle} {start}");
                let u = if turn > 0.0 {
                    range(a, a + TAU)
                } else {
                    range(b, b + TAU)
                };
                let surface =
                    Cylinder::new(axis, 3.0, u, range(-10.0, 10.0), Tolerance::default()).unwrap();
                assert_on_surface(&circle, &surface, p.as_ref(), 1e-12 * 20.0);
            }
        }
    }
}

#[test]
fn an_oblique_ellipse_on_a_cylinder_has_no_closed_form() {
    let axis = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = Cylinder::new(
        axis,
        1.0,
        range(-PI, PI),
        range(-10.0, 10.0),
        Tolerance::default(),
    )
    .unwrap();
    let tilt = 0.5_f64;
    let cut = frame(
        [0.0, 0.0, 0.0],
        [tilt.sin(), 0.0, tilt.cos()],
        [tilt.cos(), 0.0, -tilt.sin()],
    );
    let ellipse = Ellipse::new(
        cut,
        1.0 / tilt.cos(),
        1.0,
        ParameterRange::FULL_TURN,
        Tolerance::default(),
    )
    .unwrap();
    // It does lie on the cylinder: its sinusoid in (u, v) is fitted instead.
    let p = ellipse.evaluate(0.3).unwrap();
    assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-15);
    assert!(closed_form_pcurve(&ellipse, &surface, Tolerance::default()).is_none());
}

/// A curve of a kind the function does not know.
struct Unknown(Line);

impl Curve for Unknown {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn rcad_geometry::Curve + Send + Sync>, rcad_geometry::GeometryError>
    {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }
    fn evaluate(&self, u: f64) -> Result<Point3, rcad_geometry::GeometryError> {
        self.0.evaluate(u)
    }
    fn derivatives(
        &self,
        u: f64,
        order: usize,
    ) -> Result<rcad_geometry::CurveDerivatives, rcad_geometry::GeometryError> {
        self.0.derivatives(u, order)
    }
    fn bounding_box(&self) -> Result<rcad_geometry::BoundingBox, rcad_geometry::GeometryError> {
        self.0.bounding_box()
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A surface of a kind the function does not know.
struct UnknownSurface(Plane);

impl Surface for UnknownSurface {
    fn u_domain(&self) -> ParameterRange {
        self.0.u_domain()
    }
    fn v_domain(&self) -> ParameterRange {
        self.0.v_domain()
    }
    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, rcad_geometry::GeometryError> {
        self.0.evaluate(u, v)
    }
    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<rcad_geometry::SurfaceDerivatives, rcad_geometry::GeometryError> {
        self.0.derivatives(u, v, order)
    }
    fn normal(&self, u: f64, v: f64) -> Result<Vector3, rcad_geometry::GeometryError> {
        self.0.normal(u, v)
    }
    fn bounding_box(&self) -> Result<rcad_geometry::BoundingBox, rcad_geometry::GeometryError> {
        self.0.bounding_box()
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<Arc<dyn Surface + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }
}

#[test]
fn a_curve_or_surface_of_an_unknown_kind_has_no_closed_form() {
    let world = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let line = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(0.0, 1.0),
        Tolerance::default(),
    )
    .unwrap();
    let t = Tolerance::default();
    assert!(closed_form_pcurve(&line, &plane(world), t).is_some());
    assert!(closed_form_pcurve(&Unknown(line), &plane(world), t).is_none());
    assert!(closed_form_pcurve(&line, &UnknownSurface(plane(world)), t).is_none());
}
