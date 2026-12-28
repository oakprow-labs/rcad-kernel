//! Surfaces and hand-built results, each worked out on paper, that the
//! accepted and damaged tests share. The 3D curves are exact; the p-curves
//! are `closed_form_pcurve`'s, except the cosine ones of the two cylinders,
//! which no closed form covers.

use geometry::{
    BoundingBox, Circle, Curve, Curve2, Curve2Derivatives, CurveDerivatives, Cylinder, Ellipse,
    Frame, GeometryError, Line, ParameterRange, Plane, Point2, Point3, RigidTransform, Surface,
    Vector2, Vector3, closed_form_pcurve,
};
use numeric::Tolerance;
use rcad_intersect::{
    Contact, CurveParameter, Facing, IntersectionCurve, IntersectionPoint, SurfaceIntersection,
};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

pub fn tol() -> Tolerance {
    Tolerance::default()
}

pub fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

pub fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        tol(),
    )
    .unwrap()
}

pub fn plane(f: Frame, u: (f64, f64), v: (f64, f64)) -> Plane {
    Plane::new(f, range(u.0, u.1), range(v.0, v.1), tol()).unwrap()
}

pub fn cylinder(f: Frame, radius: f64, u: ParameterRange, v: (f64, f64)) -> Cylinder {
    Cylinder::new(f, radius, u, range(v.0, v.1), tol()).unwrap()
}

/// A case: two surfaces and a result that is right for them.
pub struct Case {
    pub first: Box<dyn Surface>,
    pub second: Box<dyn Surface>,
    pub result: SurfaceIntersection,
}

pub fn closed_form(curve: &dyn Curve, surface: &dyn Surface) -> Arc<dyn Curve2 + Send + Sync> {
    closed_form_pcurve(curve, surface, tol()).expect("a closed form exists")
}

/// An exact curve on both surfaces, with the closed-form p-curves.
pub fn exact_curve(
    curve: impl Curve + Send + Sync + 'static,
    first: &dyn Surface,
    second: &dyn Surface,
    closed: bool,
) -> IntersectionCurve {
    let pcurve_first = closed_form(&curve, first);
    let pcurve_second = closed_form(&curve, second);
    IntersectionCurve::new(Arc::new(curve), pcurve_first, pcurve_second, 0.0, closed)
}

pub fn line(origin: [f64; 3], direction: [f64; 3], length: f64) -> Line {
    Line::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(direction[0], direction[1], direction[2]),
        range(0.0, length),
        tol(),
    )
    .unwrap()
}

fn found(curves: Vec<IntersectionCurve>, points: Vec<IntersectionPoint>) -> SurfaceIntersection {
    SurfaceIntersection::from_parts(curves, points)
}

/// The plane z = 0 and the plane x = 0, both 20 across: the line along y.
pub fn plane_plane_line() -> Case {
    let first = plane(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-10.0, 10.0),
        (-10.0, 10.0),
    );
    let second = plane(
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (-10.0, 10.0),
        (-10.0, 10.0),
    );
    let curve = exact_curve(
        line([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], 20.0),
        &first,
        &second,
        false,
    );
    Case {
        result: found(vec![curve], vec![]),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The plane z = 1 and a cylinder of radius 2 about the z axis, whose full
/// turn starts at `u_start`: a circle. The circle's own parameter starts at
/// angle 0, so for a `u_start` above 0 its p-curve crosses the seam.
pub fn plane_cylinder_circle(u_start: f64) -> Case {
    let first = plane(
        frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let second = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        range(u_start, u_start + TAU),
        (0.0, 3.0),
    );
    let circle = Circle::new(
        frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    let curve = exact_curve(circle, &first, &second, true);
    Case {
        result: found(vec![curve], vec![]),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The plane y = 0 through the axis of a cylinder of radius 2: two lines.
pub fn plane_cylinder_two_lines() -> Case {
    let first = plane(
        frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let second = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        (0.0, 3.0),
    );
    let right = exact_curve(
        line([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0),
        &first,
        &second,
        false,
    );
    let left = exact_curve(
        line([-2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0),
        &first,
        &second,
        false,
    );
    Case {
        result: found(vec![right, left], vec![]),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The plane x = 2 against a cylinder of radius 2 about the z axis: they
/// touch along a line. The plane reaches from z = `low` up to 4 in z.
pub fn plane_cylinder_tangent(low: f64) -> (Plane, Cylinder) {
    let first = plane(
        frame([2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (-5.0, 5.0),
        (low, 4.0),
    );
    let second = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        (0.0, 3.0),
    );
    (first, second)
}

/// The touching line, from z = 0 to 3.
pub fn plane_cylinder_touching_line() -> Case {
    let (first, second) = plane_cylinder_tangent(0.0);
    let curve = exact_curve(
        line([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0),
        &first,
        &second,
        false,
    )
    .with_contact(Contact::Tangent);
    Case {
        result: found(vec![curve], vec![]),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The same plane reaching from z = 3: it touches the cylinder's patch at
/// the one point (2, 0, 3).
pub fn plane_cylinder_isolated_point() -> Case {
    let (first, second) = plane_cylinder_tangent(3.0);
    let point = IntersectionPoint::isolated(
        Point3::new(2.0, 0.0, 3.0),
        Point2::new(0.0, 3.0),
        Point2::new(0.0, 3.0),
    );
    Case {
        result: found(vec![], vec![point]),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The plane z = 0 twice, the second turned to face down when `opposite`.
pub fn coincident_planes(opposite: bool) -> Case {
    let first = plane(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let z = if opposite { -1.0 } else { 1.0 };
    let second = plane(
        frame([0.0; 3], [0.0, 0.0, z], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let facing = if opposite {
        Facing::Opposite
    } else {
        Facing::Same
    };
    Case {
        result: SurfaceIntersection::coincident(facing, 0.0),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The plane z = 10 against a cylinder that ends at z = 3.
pub fn plane_cylinder_apart() -> Case {
    let first = plane(
        frame([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let second = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        (0.0, 3.0),
    );
    Case {
        result: SurfaceIntersection::Empty,
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// A curve `(u0 + du t, v0 + amplitude cos t)` in a cylinder's parameters.
#[derive(Debug, Clone)]
pub struct Wave {
    pub u0: f64,
    pub du: f64,
    pub v0: f64,
    pub amplitude: f64,
    pub domain: ParameterRange,
}

impl Curve2 for Wave {
    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain.check(t)?;
        Ok(Point2::new(
            self.u0 + self.du * t,
            self.v0 + self.amplitude * t.cos(),
        ))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.domain.check(t)?;
        let point = Point2::new(self.u0 + self.du * t, self.v0 + self.amplitude * t.cos());
        Curve2Derivatives::from_fn(point, order, |k| {
            let angle = t + k as f64 * FRAC_PI_2;
            let du = if k == 1 { self.du } else { 0.0 };
            Vector2::new(du, self.amplitude * angle.cos())
        })
    }

    fn restricted(
        &self,
        range: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self {
            domain: range,
            ..self.clone()
        }))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// A p-curve that reports its inner curve's domain but cannot be evaluated.
pub struct Unevaluable(pub Arc<dyn Curve2 + Send + Sync>);

impl Curve2 for Unevaluable {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, _t: f64) -> Result<Point2, GeometryError> {
        Err(GeometryError::Overflow)
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.0.derivatives(t, order)
    }

    fn restricted(
        &self,
        range: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        self.0.restricted(range)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// A curve that reports its inner curve's domain but cannot be evaluated.
pub struct UnevaluableCurve(pub Arc<dyn Curve + Send + Sync>);

impl Curve for UnevaluableCurve {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, _u: f64) -> Result<Point3, GeometryError> {
        Err(GeometryError::Overflow)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.0.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }

    fn restricted(
        &self,
        range: ParameterRange,
        tol: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        self.0.restricted(range, tol)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(
        &self,
        transform: &RigidTransform,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        self.0.moved(transform)
    }
}

/// The plane z = 1 and a cylinder of radius 2 about the z axis whose `u`
/// domain is three quarters of a turn, `[3 pi / 2, 3 pi]`, with the arc of
/// angles `[3 pi / 2, 3 pi]` and a p-curve at `u = t - 2 pi`, which is a turn
/// below the domain and congruent to it.
pub fn plane_cylinder_half_turn_domain() -> Case {
    let first = plane(
        frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let second = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        range(3.0 * FRAC_PI_2, 3.0 * PI),
        (0.0, 3.0),
    );
    let half = Circle::new(
        frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        range(3.0 * FRAC_PI_2, 3.0 * PI),
        tol(),
    )
    .unwrap();
    let pcurve_first = closed_form(&half, &first);
    let pcurve_second = Arc::new(
        geometry::Line2::new(
            Point2::new(0.0, 1.0),
            Vector2::new(1.0, 0.0),
            range(3.0 * FRAC_PI_2, 3.0 * PI),
        )
        .unwrap(),
    );
    let curve = IntersectionCurve::new(Arc::new(half), pcurve_first, pcurve_second, 0.0, false);
    Case {
        result: found(vec![curve], vec![]),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// Two cylinders of radius 2, with axes along z and x through the origin:
/// two ellipses, in the planes z = x and z = -x, crossing at (0, 2, 0) and
/// (0, -2, 0). The second cylinder's p-curves run past its seam.
pub fn cylinder_cylinder_lens() -> Case {
    let first = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        (-3.0, 3.0),
    );
    let second = cylinder(
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        (-3.0, 3.0),
    );
    let ellipse = |z_sign: f64, first_v: f64, second_u: f64| {
        let tilt = Ellipse::new(
            frame([0.0; 3], [-z_sign, 0.0, 1.0], [1.0, 0.0, z_sign]),
            2.0 * 2.0_f64.sqrt(),
            2.0,
            ParameterRange::FULL_TURN,
            tol(),
        )
        .unwrap();
        let wave = |u0: f64, du: f64, amplitude: f64| -> Arc<dyn Curve2 + Send + Sync> {
            Arc::new(Wave {
                u0,
                du,
                v0: 0.0,
                amplitude,
                domain: ParameterRange::FULL_TURN,
            })
        };
        IntersectionCurve::new(
            Arc::new(tilt),
            wave(0.0, 1.0, first_v),
            wave(second_u, -z_sign, 2.0),
            0.0,
            true,
        )
    };
    let curves = vec![
        ellipse(1.0, 2.0, FRAC_PI_2),
        ellipse(-1.0, -2.0, -FRAC_PI_2),
    ];
    let crossing = |y: f64, t: f64| {
        let uv_second = if y > 0.0 { 0.0 } else { PI };
        IntersectionPoint::crossing(
            Point3::new(0.0, y, 0.0),
            Point2::new(t, 0.0),
            Point2::new(uv_second, 0.0),
            vec![CurveParameter::new(0, t), CurveParameter::new(1, t)],
        )
    };
    Case {
        result: found(
            curves,
            vec![crossing(2.0, FRAC_PI_2), crossing(-2.0, 3.0 * FRAC_PI_2)],
        ),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// The cases whose results are right, by name.
pub fn accepted() -> Vec<(&'static str, Case)> {
    vec![
        ("plane and plane", plane_plane_line()),
        ("plane and cylinder, circle", plane_cylinder_circle(0.0)),
        ("circle across the seam", plane_cylinder_circle(1.0)),
        ("plane through the axis", plane_cylinder_two_lines()),
        ("plane touching a cylinder", plane_cylinder_touching_line()),
        ("plane touching at a point", plane_cylinder_isolated_point()),
        ("the same plane", coincident_planes(false)),
        ("the same plane, facing away", coincident_planes(true)),
        ("a plane above a cylinder", plane_cylinder_apart()),
        ("two cylinders, a lens", cylinder_cylinder_lens()),
    ]
}

/// The result of `case` as it reads with the two surfaces taken the other
/// way round: each curve's p-curves swapped, each point's parameters too.
pub fn swapped(case: &Case) -> SurfaceIntersection {
    let curves = case
        .result
        .curves()
        .iter()
        .map(|c| {
            IntersectionCurve::new(
                c.curve.clone(),
                c.pcurve_second.clone(),
                c.pcurve_first.clone(),
                c.error,
                c.closed,
            )
            .with_contact(c.contact)
        })
        .collect();
    let points = case
        .result
        .points()
        .iter()
        .map(|p| {
            let mut q = p.clone();
            q.uv_first = p.uv_second;
            q.uv_second = p.uv_first;
            q
        })
        .collect();
    SurfaceIntersection::from_parts(curves, points)
}

/// What the checker says about `result` for the surfaces of `case`, with
/// the default tolerance and options.
pub fn violations_of(case: &Case, result: &SurfaceIntersection) -> Vec<crate::support::Violation> {
    crate::support::intersection_violations(
        case.first.as_ref(),
        case.second.as_ref(),
        result,
        tol(),
        &crate::support::CheckOptions::default(),
    )
}

/// `curve` with only its 3D curve replaced.
pub fn with_curve(
    curve: &IntersectionCurve,
    replacement: impl Curve + Send + Sync + 'static,
) -> IntersectionCurve {
    IntersectionCurve::new(
        Arc::new(replacement),
        curve.pcurve_first.clone(),
        curve.pcurve_second.clone(),
        curve.error,
        curve.closed,
    )
    .with_contact(curve.contact)
}

/// `result` with its curves and points handed to `damage`.
pub fn damaged(
    result: &SurfaceIntersection,
    damage: impl FnOnce(&mut Vec<IntersectionCurve>, &mut Vec<IntersectionPoint>),
) -> SurfaceIntersection {
    let mut curves = result.curves().to_vec();
    let mut points = result.points().to_vec();
    damage(&mut curves, &mut points);
    let mut out = SurfaceIntersection::from_parts(curves.clone(), points.clone());
    if let SurfaceIntersection::Found {
        curves: c,
        points: p,
        ..
    } = &mut out
    {
        *c = curves;
        *p = points;
    }
    out
}

/// The plane z = 0 and the same plane raised by `gap` and facing the same
/// way, with the result that says so and states `gap` as the deviation.
pub fn coincident_planes_apart(gap: f64) -> Case {
    let first = plane(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let second = plane(
        frame([0.0, 0.0, gap], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    Case {
        result: SurfaceIntersection::coincident(Facing::Same, gap),
        first: Box::new(first),
        second: Box::new(second),
    }
}

/// A plane `gap` short of tangent to a cylinder of radius 1 about the z
/// axis, cutting it in two lines `2 sqrt(2 gap)` apart, about, for a gap of
/// 1.1e-5, 0.0094 mm.
pub fn plane_nearly_tangent(gap: f64) -> Case {
    let depth = 1.0 - gap;
    let half = (1.0 - depth * depth).sqrt();
    let first = plane(
        frame([0.0, depth, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let second = cylinder(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        1.0,
        ParameterRange::FULL_TURN,
        (0.0, 3.0),
    );
    let lines = [half, -half]
        .map(|x| {
            exact_curve(
                line([x, depth, 0.0], [0.0, 0.0, 1.0], 3.0),
                &first,
                &second,
                false,
            )
        })
        .to_vec();
    Case {
        result: found(lines, vec![]),
        first: Box::new(first),
        second: Box::new(second),
    }
}
