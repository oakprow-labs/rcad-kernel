//! Shared by the end-derivative tests of P4-15 (`loft_ends*.rs`,
//! `loft_neighbour*.rs`): section fixtures, the vectors given at an end, the
//! field they define, and two test-only neighbours (a sphere parameterised by
//! the rational circle's own parameter, and the angle path of a circle on a
//! `geometry::Cylinder`).
//!
//! Written before the implementation; uses only public API.
#![allow(dead_code)]

use crate::common::*;
use geometry::{
    BoundarySide, BoundingBox, Curve, Curve2, Curve2Derivatives, GeometryError, Line2, NormalScale,
    ParameterRange, PathSide, Point2, Point3, Surface, SurfaceDerivatives, Vector2, Vector3,
    curvature_mismatch,
};
use numeric::Tolerance;
use nurbs::NurbsSurface;
use nurbs::{AngleMap, NurbsCurve};
use rcad_construct::{
    ConstructError, DomainMap, EndDerivatives, Loft, LoftEnds, LoftOptions, LoftSection,
    loft_with_ends,
};
use std::any::Any;
use std::f64::consts::TAU;

// ---- building the API's values ----

/// Derivatives for one end: the tangents, and the curvatures if given.
pub fn derivatives(first: Vec<Vec<Vector3>>, second: Option<Vec<Vec<Vector3>>>) -> EndDerivatives {
    let end = EndDerivatives::new(first);
    match second {
        Some(second) => end.with_second(second),
        None => end,
    }
}

/// Both ends of a loft, each free when `None`.
pub fn loft_ends(first: Option<EndDerivatives>, last: Option<EndDerivatives>) -> LoftEnds {
    let mut ends = LoftEnds::default();
    if let Some(first) = first {
        ends = ends.with_first(first);
    }
    if let Some(last) = last {
        ends = ends.with_last(last);
    }
    ends
}

/// The sections as the loft takes them, none sharp.
pub fn plain(sections: &[Vec<NurbsCurve>]) -> Vec<LoftSection> {
    sections
        .iter()
        .map(|segments| LoftSection::curves(segments.clone()))
        .collect()
}

/// `loft_with_ends` through sections with none sharp.
pub fn ends_loft(
    sections: &[Vec<NurbsCurve>],
    ends: &LoftEnds,
    options: LoftOptions,
    tolerance: Tolerance,
) -> Result<Loft, ConstructError> {
    loft_with_ends(&plain(sections), ends, options, tolerance)
}

// ---- section fixtures ----

/// Control points of `c` moved by `(dx, dy, dz)`: same knots, same weights.
pub fn moved(c: &NurbsCurve, dx: f64, dy: f64, dz: f64) -> NurbsCurve {
    let points = c
        .control_points()
        .iter()
        .map(|q| p(q.x + dx, q.y + dy, q.z + dz))
        .collect();
    spline_curve(
        c.degree(),
        c.knots().as_slice().to_vec(),
        points,
        c.weights().to_vec(),
    )
}

/// Control points multiplied by `f`: same knots, same weights.
pub fn scaled(c: &NurbsCurve, f: f64) -> NurbsCurve {
    let points = c
        .control_points()
        .iter()
        .map(|q| p(q.x * f, q.y * f, q.z * f))
        .collect();
    spline_curve(
        c.degree(),
        c.knots().as_slice().to_vec(),
        points,
        c.weights().to_vec(),
    )
}

/// One segment, a line at height `k`.
pub fn line_section(k: usize) -> Vec<NurbsCurve> {
    let k = k as f64;
    vec![line_curve(
        p(0.0, 0.0, k),
        p(1.0 + 0.5 * k, 0.25 * k, k),
        0.0,
        1.0,
    )]
}

/// Two segments, open, joined exactly, at height `k`; the domains differ.
pub fn bend_section(k: usize) -> Vec<NurbsCurve> {
    let kf = k as f64;
    let corner = p(1.0 + 0.5 * kf, 0.5, kf);
    vec![
        line_curve(p(0.0, 0.0, kf), corner, 0.0, 1.0),
        line_curve(corner, p(2.0, 1.0 + 0.25 * kf, kf + 0.25), 3.0, 5.0),
    ]
}

/// Three segments, closed exactly (every joint and the seam are bit-equal).
pub fn triangle_section(k: usize) -> Vec<NurbsCurve> {
    let (s, h) = (1.0 + 0.5 * k as f64, k as f64);
    let (v0, v1, v2) = (p(0.0, 0.0, h), p(4.0 * s, 0.0, h), p(s, 3.0 * s, h + 0.25));
    vec![
        line_curve(v0, v1, 0.0, 1.0),
        line_curve(v1, v2, 0.0, 2.0),
        line_curve(v2, v0, 5.0, 6.0),
    ]
}

/// A rational full circle (one closed segment), radius `1 + k/4`, at height
/// `3k/4`.
pub fn circle_section(k: usize) -> Vec<NurbsCurve> {
    let kf = k as f64;
    vec![circle_curve(
        unit_frame_at(0.75 * kf),
        1.0 + 0.25 * kf,
        range(0.0, TAU),
    )]
}

/// Sections of different degree and knots, all on `[0, 1]` except one on
/// `[2, 5]` (`k % 4 == 3`), so that compatibility elevates, inserts knots and
/// maps the domain. Section `k` is raised by `k`.
pub fn mixed_section(k: usize) -> Vec<NurbsCurve> {
    let size = 1.0 + 0.5 * k as f64;
    let c = match k % 4 {
        0 => curve_with_knots(2, 0.0, 1.0, &[0.5], size),
        1 => bezier_curve(3, 0.0, 1.0, size),
        2 => curve_with_knots(3, 0.0, 1.0, &[0.25, 0.75], size),
        _ => curve_with_knots(2, 2.0, 5.0, &[3.0], size),
    };
    vec![moved(&c, 0.0, 0.0, k as f64)]
}

// ---- the vectors given at an end ----

/// A smooth family of nonzero first-derivative vectors (length above 1.7) at
/// position `x`, and second-derivative vectors.
pub fn vector_at(x: f64, order: usize) -> Vector3 {
    if order == 1 {
        v(
            1.0 + 0.25 * (0.7 * x).cos(),
            0.5 * (0.9 * x).sin(),
            2.0 + 0.25 * (0.5 * x).sin(),
        )
    } else {
        v(
            0.5 * (0.3 * x + 1.0).sin(),
            0.25 * (0.8 * x).cos(),
            0.125 * x.sin(),
        )
    }
}

/// `[segment][index]`, one vector per control point of each given curve, times
/// `scale`. A joint takes the same vector from both segments (bit for bit);
/// for a `closed` section so does the seam. `phase` moves the family along,
/// so that the two ends of a loft get different vectors.
pub fn tangent_vectors(
    section: &[NurbsCurve],
    closed: bool,
    order: usize,
    scale: f64,
    phase: f64,
) -> Vec<Vec<Vector3>> {
    let total: usize = section.iter().map(|c| c.control_points().len() - 1).sum();
    let mut offset = 0;
    section
        .iter()
        .map(|c| {
            let n = c.control_points().len();
            let row = (0..n)
                .map(|i| {
                    let mut g = offset + i;
                    if closed && g == total {
                        g = 0;
                    }
                    vector_at(g as f64 + phase, order) * scale
                })
                .collect();
            offset += n - 1;
            row
        })
        .collect()
}

/// The field `D(t) = sum N_i w_i T_i / sum N_i w_i` of the spec: the given
/// curve's knots and weights with the vectors as points.
pub fn field_curve(curve: &NurbsCurve, vectors: &[Vector3]) -> NurbsCurve {
    assert_eq!(vectors.len(), curve.control_points().len());
    spline_curve(
        curve.degree(),
        curve.knots().as_slice().to_vec(),
        vectors.iter().map(|t| p(t.x, t.y, t.z)).collect(),
        curve.weights().to_vec(),
    )
}

/// The field's value at `t` as a vector.
pub fn field_at(field: &NurbsCurve, t: f64) -> Vector3 {
    let q = field.point_at(t).unwrap();
    v(q.x, q.y, q.z)
}

/// The given curve's parameter that the compatible parameter `u` is: the
/// inverse of the segment's map, with its ends exact, clamped into the given
/// curve's domain against rounding.
pub fn given_parameter(map: &DomainMap, u: f64) -> f64 {
    let inverse = DomainMap {
        from: map.to,
        to: map.from,
    };
    inverse.apply(u).clamp(map.from.start(), map.from.end())
}

/// The smallest nonzero span between neighbouring distinct knots.
pub fn smallest_span(knots: &[f64]) -> f64 {
    knots
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|d| *d > 0.0)
        .fold(f64::INFINITY, f64::min)
}

pub fn diff_length(a: Vector3, b: Vector3) -> f64 {
    (a - b).length()
}

pub fn neg(a: Vector3) -> Vector3 {
    a * -1.0
}

// ---- test neighbours ----

/// A sphere through the rational circle `curve` (the equator, in the plane of
/// its centre `c`, axis `z`), by the circle's own parameter:
/// `S(t, phi) = c + cos(phi) (C(t) - c) + R sin(phi) z`.
/// `v` is the latitude `phi`; `u` is the curve's parameter, so that a loft's
/// boundary and the sphere's are both `Line2` paths.
pub struct Sphere {
    pub curve: NurbsCurve,
    pub centre: Point3,
    pub radius: f64,
    pub v: ParameterRange,
}

impl Sphere {
    pub fn new(curve: NurbsCurve, centre: Point3, radius: f64, v: ParameterRange) -> Self {
        Self {
            curve,
            centre,
            radius,
            v,
        }
    }

    /// The point at latitude `phi` below the equator-like circle `C`.
    pub fn point(&self, c: Point3, phi: f64) -> Point3 {
        let r = c - self.centre;
        self.centre + r * phi.cos() + v(0.0, 0.0, self.radius * phi.sin())
    }
}

impl Surface for Sphere {
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn Surface + Send + Sync>, GeometryError> {
        unimplemented!("not moved in this test")
    }
    fn u_domain(&self) -> ParameterRange {
        self.curve.domain()
    }
    fn v_domain(&self) -> ParameterRange {
        self.v
    }
    fn evaluate(&self, u: f64, vv: f64) -> Result<Point3, GeometryError> {
        self.u_domain().check(u)?;
        self.v.check(vv)?;
        let c = Curve::evaluate(&self.curve, u)?;
        Ok(self.point(c, vv))
    }
    fn derivatives(
        &self,
        u: f64,
        vv: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.u_domain().check(u)?;
        self.v.check(vv)?;
        let d = self.curve.derivatives(u, 2)?;
        let c = d.point();
        let (c1, c2) = (d.get(1).unwrap(), d.get(2).unwrap());
        let r = c - self.centre;
        let z = v(0.0, 0.0, self.radius);
        let (sn, cs) = vv.sin_cos();
        let point = self.point(c, vv);
        if order > 2 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 2,
            });
        }
        SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => c1 * cs,
            (0, 1) => r * -sn + z * cs,
            (2, 0) => c2 * cs,
            (1, 1) => c1 * -sn,
            (0, 2) => r * -cs + z * -sn,
            _ => unreachable!(),
        })
    }
    fn normal(&self, u: f64, vv: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, vv, 1)?;
        d.get(1, 0)
            .unwrap()
            .cross(d.get(0, 1).unwrap())
            .normalized()
    }
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let r = self.radius;
        let c = self.centre;
        BoundingBox::from_corners(p(c.x - r, c.y - r, c.z - r), p(c.x + r, c.y + r, c.z + r))
    }
}

/// The path `t -> (angle(t), height)` of a full-turn rational circle (made by
/// `NurbsCurve::from_circle`, radius `radius`) on a `geometry::Cylinder` whose
/// section at `v = 0` is the same circle. `angle` is arc length over radius, so
/// its derivatives are `|C'|/R` and `C'.C'' / (R |C'|)`.
pub struct AnglePath {
    pub curve: NurbsCurve,
    pub map: AngleMap,
    pub radius: f64,
    pub height: f64,
}

impl AnglePath {
    pub fn new(curve: NurbsCurve, map: AngleMap, radius: f64, height: f64) -> Self {
        Self {
            curve,
            map,
            radius,
            height,
        }
    }
}

impl Curve2 for AnglePath {
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn domain(&self) -> ParameterRange {
        self.curve.domain()
    }
    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain().check(t)?;
        let angle = self.map.angle_at(t).expect("angle in domain");
        Ok(Point2::new(angle, self.height))
    }
    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let point = self.evaluate(t)?;
        if order > 2 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 2,
            });
        }
        let d = self.curve.derivatives(t, 2)?;
        let (c1, c2) = (d.get(1).unwrap(), d.get(2).unwrap());
        let speed = c1.length();
        Curve2Derivatives::from_fn(point, order, |k| match k {
            1 => Vector2::new(speed / self.radius, 0.0),
            _ => Vector2::new(c1.dot(c2) / (self.radius * speed), 0.0),
        })
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// The angle in `[0, pi/2]` between two unit normals, ignoring orientation
/// (`atan2` of the cross and dot products of `a` and the side-flipped `b`).
pub fn normal_angle(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b).abs())
}

// ---- the sphere and boundary measures of part a and part b ----

pub const R: f64 = 2.0;
pub const LAMBDA: f64 = 0.5;

pub fn equator() -> NurbsCurve {
    circle_curve(unit_frame_at(0.0), R, range(0.0, TAU))
}

/// The circle at latitude `phi` of the sphere through `equator`: the same knots
/// and weights, each point `cos(phi) P + R sin(phi) z` (the centre is the
/// origin).
pub fn at_latitude(equator: &NurbsCurve, phi: f64) -> NurbsCurve {
    let points = equator
        .control_points()
        .iter()
        .map(|q| p(q.x * phi.cos(), q.y * phi.cos(), R * phi.sin()))
        .collect();
    spline_curve(
        equator.degree(),
        equator.knots().as_slice().to_vec(),
        points,
        equator.weights().to_vec(),
    )
}

/// The exact vectors of the sphere `S(t, phi)` of `ends_common::Sphere` at
/// latitude `phi0`, for a loft whose `v` is `phi0 + LAMBDA * v`, one per
/// control point `P` of the *equator* (the section at `phi0` has the same knots
/// and weights, so the field is the same): `S_v = lambda (-sin(phi0) C + R
/// cos(phi0) z)` and `S_vv = -lambda^2 (cos(phi0) C + R sin(phi0) z)`. Both are
/// affine in `C`, so their fields are exactly those of the sphere. At the
/// equator `T1 = lambda R z` and `T2 = -lambda^2 P`.
pub fn sphere_vectors(equator: &NurbsCurve, phi0: f64) -> (Vec<Vector3>, Vec<Vector3>) {
    let (sn, cs) = phi0.sin_cos();
    let first = equator
        .control_points()
        .iter()
        .map(|q| v(-sn * q.x, -sn * q.y, R * cs) * LAMBDA)
        .collect();
    let second = equator
        .control_points()
        .iter()
        .map(|q| v(cs * q.x, cs * q.y, R * sn) * (-LAMBDA * LAMBDA))
        .collect();
    (first, second)
}

/// What the loft's boundary at `v = 0` measures against a neighbour.
pub struct Measured {
    pub gap: f64,
    pub angle: f64,
    pub curvature: f64,
}

/// Position gap and normal angle by direct evaluation at 49 `u`, and the
/// curvature mismatch by task 29 (16 samples), for the loft's `v = 0` boundary
/// against `neighbour` along `path`. The loft is on the `+v` side of its path,
/// the neighbour on its `-v` side.
pub fn measure(
    surface: &NurbsSurface,
    neighbour: &dyn Surface,
    path: &dyn Curve2,
    size: f64,
) -> Measured {
    let dom = surface.u_domain();
    let (mut gap, mut angle) = (0.0f64, 0.0f64);
    for u in spaced(dom.start(), dom.end(), 48) {
        let q = path.evaluate(u).unwrap();
        let there = neighbour.evaluate(q.u, q.v).unwrap();
        gap = gap.max((surface.point_at(u, 0.0).unwrap() - there).length());
        let a = surface.normal(u, 0.0).unwrap();
        let b = neighbour.normal(q.u, q.v).unwrap();
        angle = angle.max(normal_angle(a, b));
    }
    let loft_path = Line2::new(Point2::new(dom.start(), 0.0), Vector2::new(1.0, 0.0), dom).unwrap();
    let a = BoundarySide {
        surface,
        path: &loft_path,
        interior: PathSide::Left,
        scale: NormalScale::from_samples(surface, size, dom, surface.v_domain(), 9).unwrap(),
    };
    let b = BoundarySide {
        surface: neighbour,
        path,
        interior: PathSide::Right,
        scale: NormalScale::from_samples(
            neighbour,
            size,
            neighbour.u_domain(),
            neighbour.v_domain(),
            9,
        )
        .unwrap(),
    };
    let found = curvature_mismatch(&a, &b, dom, 16, tolerance()).unwrap();
    assert_eq!(found.skipped, 0, "no sample left out");
    Measured {
        gap,
        angle,
        curvature: found.worst.expect("compared").value,
    }
}

// ---- bounds ----

pub fn n_v(surface: &NurbsSurface) -> usize {
    surface.v_knots().control_point_count()
}

/// `16 n_v p^k eps M / h^k`, derived in the module comment of `loft_ends.rs`.
pub fn derivative_bound(surface: &NurbsSurface, m: f64, order: usize) -> f64 {
    let h = smallest_span(surface.v_knots().as_slice());
    let p = surface.v_degree() as f64;
    16.0 * n_v(surface) as f64 * p.powi(order as i32) * EPS * m / h.powi(order as i32)
}

/// Normal angles carry the derivative error over the size of the vector:
/// `derivative_bound(order 1) / |S_v|`, with `|S_v| >= lambda R` and 4 for the
/// two surfaces and the cross product.
pub fn angle_bound(surface: &NurbsSurface) -> f64 {
    4.0 * derivative_bound(surface, 2.0 * R, 1) / (LAMBDA * R)
}

/// Curvature carries the second derivative's error over `|S_v|^2`.
pub fn curvature_bound(surface: &NurbsSurface) -> f64 {
    4.0 * derivative_bound(surface, 2.0 * R, 2) / (LAMBDA * R).powi(2)
}
