//! The nearest point on a line, circle, ellipse, plane, cylinder, cone, sphere
//! or torus to a point.
//!
//! Each shape gets an inherent `nearest_point` rather than a method of
//! [`Curve`] or [`Surface`], whose implementors outside this crate would
//! otherwise stop compiling.

use crate::{
    Circle, Cone, Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane,
    Point3, Sphere, Surface, Torus,
};
use numeric::Tolerance;
use std::f64::consts::TAU;

/// The point of a curve nearest to a given point.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct CurveNearest {
    /// The parameter of the nearest point, inside the curve's domain.
    pub parameter: f64,
    /// The distance from the given point to the nearest point, in millimetres.
    pub distance: f64,
}

impl CurveNearest {
    /// A result for a curve defined outside this crate, such as a spline.
    pub const fn new(parameter: f64, distance: f64) -> Self {
        Self {
            parameter,
            distance,
        }
    }
}

/// The point of a surface nearest to a given point.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SurfaceNearest {
    /// The first parameter of the nearest point, inside the surface's `u` domain.
    pub u: f64,
    /// The second parameter of the nearest point, inside the surface's `v` domain.
    pub v: f64,
    /// The distance from the given point to the nearest point, in millimetres.
    pub distance: f64,
}

/// The coordinates of `p` in `frame`, or an error if `p` or the result is not
/// finite.
fn local(frame: &Frame, p: Point3) -> Result<(f64, f64, f64), GeometryError> {
    if !p.is_finite() {
        return Err(GeometryError::NonFinitePoint);
    }
    let d = p - frame.origin();
    let c = (
        d.dot(frame.x_axis()),
        d.dot(frame.y_axis()),
        d.dot(frame.z_axis()),
    );
    if c.0.is_finite() && c.1.is_finite() && c.2.is_finite() {
        Ok(c)
    } else {
        Err(GeometryError::Overflow)
    }
}

fn clamp(value: f64, domain: ParameterRange) -> f64 {
    value.max(domain.start()).min(domain.end())
}

fn finite(distance: f64) -> Result<f64, GeometryError> {
    if distance.is_finite() {
        Ok(distance)
    } else {
        Err(GeometryError::Overflow)
    }
}

/// The angle congruent to `angle` modulo a turn that lies in `domain`, if any.
fn shift_into(angle: f64, domain: ParameterRange) -> Option<f64> {
    let shifted = domain.start() + (angle - domain.start()).rem_euclid(TAU);
    (shifted <= domain.end()).then_some(shifted)
}

/// The angle in `domain` with the least `distance` among the congruent
/// `feet` that fit in it and the two ends of the domain; ties go to the
/// earlier feet, then the start.
fn best_angle(
    feet: &[f64],
    domain: ParameterRange,
    distance: impl Fn(f64) -> f64,
) -> Result<(f64, f64), GeometryError> {
    let mut best = (domain.start(), f64::INFINITY);
    let inside = feet.iter().filter_map(|&f| shift_into(f, domain));
    for u in inside.chain([domain.start(), domain.end()]) {
        let d = distance(u);
        if d < best.1 {
            best = (u, d);
        }
    }
    finite(best.1)?;
    Ok(best)
}

impl Line {
    /// The point of the segment nearest to `p`: the foot of the perpendicular,
    /// clamped to the domain.
    ///
    /// Fails with [`GeometryError::NonFinitePoint`] if `p` is not finite, and
    /// with [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(&self, p: Point3) -> Result<CurveNearest, GeometryError> {
        if !p.is_finite() {
            return Err(GeometryError::NonFinitePoint);
        }
        let along = (p - self.origin()).dot(self.direction());
        let parameter = clamp(finite(along)?, self.domain());
        let foot = self.origin() + self.direction() * parameter;
        let distance = finite((p - foot).length())?;
        Ok(CurveNearest {
            parameter,
            distance,
        })
    }
}

impl Plane {
    /// The point of the rectangle nearest to `p`: the foot of the
    /// perpendicular with each parameter clamped to its domain.
    ///
    /// Fails with [`GeometryError::NonFinitePoint`] if `p` is not finite, and
    /// with [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(&self, p: Point3) -> Result<SurfaceNearest, GeometryError> {
        let (x, y, z) = local(self.frame(), p)?;
        let u = clamp(x, self.u_domain());
        let v = clamp(y, self.v_domain());
        let distance = finite((x - u).hypot(y - v).hypot(z))?;
        Ok(SurfaceNearest { u, v, distance })
    }
}

/// The point of a circle of `radius` in `domain` nearest to the point at
/// `(x, y)` in its plane and `z` above it.
fn nearest_on_circle(
    radius: f64,
    domain: ParameterRange,
    (x, y, z): (f64, f64, f64),
    tolerance: Tolerance,
    p: Point3,
) -> Result<(f64, f64), GeometryError> {
    if x.hypot(y) <= tolerance.linear() {
        return Err(GeometryError::AmbiguousNearest { point: p });
    }
    best_angle(&[y.atan2(x)], domain, |u| {
        (radius * u.cos() - x).hypot(radius * u.sin() - y).hypot(z)
    })
}

impl Circle {
    /// The point of the circle or arc nearest to `p`.
    ///
    /// The parameter is the angle in the domain, shifted by whole turns if
    /// need be; on an arc, a point whose own angle is outside the domain gets
    /// the nearer end.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if `p` is within the linear
    ///   tolerance of the circle's axis, distance exactly the tolerance
    ///   included, where every point of the circle is as near;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<CurveNearest, GeometryError> {
        let c = local(self.frame(), p)?;
        let (parameter, distance) =
            nearest_on_circle(self.radius(), self.domain(), c, tolerance, p)?;
        Ok(CurveNearest {
            parameter,
            distance,
        })
    }
}

/// The distance from the point at `(x, y, z)` to the point at angle `u` of the
/// circle of `radius` about the axis, at height `height`.
fn distance_to_ring(
    radius: f64,
    u: f64,
    height: f64,
    (x, y, z): (f64, f64, f64),
) -> Result<f64, GeometryError> {
    finite(
        (radius * u.cos() - x)
            .hypot(radius * u.sin() - y)
            .hypot(z - height),
    )
}

impl Cylinder {
    /// The point of the cylinder nearest to `p`: the angle as for
    /// [`Circle::nearest_point`], the height of `p` along the axis clamped to
    /// the `v` domain.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if `p` is within the linear
    ///   tolerance of the axis, distance exactly the tolerance included;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<SurfaceNearest, GeometryError> {
        let (x, y, z) = local(self.frame(), p)?;
        let v = clamp(z, self.v_domain());
        let (u, _) = nearest_on_circle(self.radius(), self.u_domain(), (x, y, 0.0), tolerance, p)?;
        let distance = distance_to_ring(self.radius(), u, v, (x, y, z))?;
        Ok(SurfaceNearest { u, v, distance })
    }
}

/// How many cells the search for the extrema of the slope of the distance uses.
const CELLS: usize = 64;

/// The root of `f` between `lo` and `hi`, by bisection, where `f` changes sign
/// there and is negative at `lo` if `rising`. `f` is not evaluated at the ends,
/// so the caller's signs for them stand.
fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64, rising: bool) -> f64 {
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if (f(mid) < 0.0) == rising {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The angles in `[-TAU, TAU]` at which the distance from `(x, y)` to the
/// ellipse with radii `a` and `b` is stationary: the roots of its slope
/// `g(u) = -(a^2 - b^2) sin u cos u + a x sin u - b y cos u`, at most four.
///
/// `g` is a trigonometric polynomial of degree two, so its own slope has at
/// most four roots too. They are found by bisection in the cells of a fixed
/// grid where the slope changes sign, and split the circle into pieces on
/// which `g` is monotone, so that a root of `g` is a sign change between the
/// ends of a piece, found by bisection again. A minimum is a root where `g`
/// goes from negative to positive; the maxima found along with it are real
/// points of the ellipse, so offering them as candidates does no harm.
///
/// Both the cells and the pieces close up round the circle, so no angle is the
/// end of the search. A cell or piece that holds angle 0 is searched at
/// negative and positive angles about it, not up to `TAU`, which falls short
/// of a turn and would lose a root within rounding below 0.
fn stationary_angles(a: f64, b: f64, x: f64, y: f64) -> ([f64; 8], usize) {
    let k = a * a - b * b;
    let slope = |u: f64| -k * u.sin() * u.cos() + a * x * u.sin() - b * y * u.cos();
    let curve = |u: f64| -k * (2.0 * u).cos() + a * x * u.cos() + b * y * u.sin();
    let cell = TAU / CELLS as f64;
    let negative: [bool; CELLS] = std::array::from_fn(|i| curve(i as f64 * cell) < 0.0);
    let mut extrema = [(0.0, 0.0); 16];
    let mut n_extrema = 0;
    for i in 0..CELLS {
        let next = (i + 1) % CELLS;
        if negative[i] != negative[next] && n_extrema < extrema.len() {
            let lo = if next == 0 { -cell } else { i as f64 * cell };
            let u = bisect(curve, lo, lo + cell, negative[i]);
            extrema[n_extrema] = (u, slope(u));
            n_extrema += 1;
        }
    }
    let mut roots = ([0.0; 8], 0);
    let mut search = |(lo, g_lo): (f64, f64), (hi, g_hi): (f64, f64)| {
        let root = if g_lo == 0.0 {
            lo
        } else if (g_lo < 0.0) != (g_hi < 0.0) && g_hi != 0.0 {
            bisect(slope, lo, hi, g_lo < 0.0)
        } else {
            return;
        };
        if roots.1 < roots.0.len() {
            roots.0[roots.1] = root;
            roots.1 += 1;
        }
    };
    let extrema = &extrema[..n_extrema];
    for (&(mut lo, g_lo), &(hi, g_hi)) in extrema.iter().zip(extrema.iter().cycle().skip(1)) {
        if lo >= hi {
            lo -= TAU;
        }
        if lo < 0.0 && hi > 0.0 {
            let zero = (0.0, slope(0.0));
            search((lo, g_lo), zero);
            search(zero, (hi, g_hi));
        } else {
            search((lo, g_lo), (hi, g_hi));
        }
    }
    roots
}

impl Ellipse {
    /// The point of the ellipse or arc nearest to `p`.
    ///
    /// The distance to the ellipse is stationary at the points whose normal
    /// passes through `p`, at most four of them. They are found as the roots
    /// of the derivative of the squared distance in the ellipse's own angle,
    /// each root bracketed and bisected to full precision. The nearest of
    /// those that fit the domain, shifted by whole turns, and of the two ends
    /// of an arc, is the answer, so an arc whose best interior point is not
    /// the global one is still right.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if two points of the ellipse are
    ///   equally near: `p` within the linear tolerance of the centre, or
    ///   within it of the major axis strictly inside the segment of that axis
    ///   between the two centres of curvature of the vertices, distance
    ///   exactly the tolerance included;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<CurveNearest, GeometryError> {
        let (x, y, z) = local(self.frame(), p)?;
        let (a, b) = (self.x_radius(), self.y_radius());
        let tol = tolerance.linear();
        let reach = (a * a - b * b).abs() / a.max(b);
        let on_major_axis = if a >= b {
            y.abs() <= tol && x.abs() < reach
        } else {
            x.abs() <= tol && y.abs() < reach
        };
        if x.hypot(y) <= tol || on_major_axis {
            return Err(GeometryError::AmbiguousNearest { point: p });
        }
        let (feet, count) = stationary_angles(a, b, x, y);
        let (parameter, distance) = best_angle(&feet[..count], self.domain(), |u| {
            (a * u.cos() - x).hypot(b * u.sin() - y).hypot(z)
        })?;
        Ok(CurveNearest {
            parameter,
            distance,
        })
    }
}

/// The angle in `domain` nearest to `(x, y)`, and the distance of `(x, y)`
/// from the axis along that angle's direction; the same angle is nearest on
/// every circle about the axis, whatever its radius, if the radius is positive.
fn nearest_angle(
    domain: ParameterRange,
    (x, y): (f64, f64),
    tolerance: Tolerance,
    p: Point3,
) -> Result<(f64, f64), GeometryError> {
    let (u, _) = nearest_on_circle(1.0, domain, (x, y, 0.0), tolerance, p)?;
    Ok((u, x * u.cos() + y * u.sin()))
}

impl Cone {
    /// The point of the cone nearest to `p`: the angle as for
    /// [`Circle::nearest_point`], which is the same on every section, and
    /// then the height at which the generator at that angle is nearest to
    /// `p`, clamped to the `v` domain.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if `p` is within the linear
    ///   tolerance of the axis, distance exactly the tolerance included;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`.
    ///
    /// Where the domain starts just past the apex, at a radius below zero,
    /// the sliver of the other side of the apex is not searched: a point
    /// within the tolerance of the apex may get a point that is as far as the
    /// tolerance from the nearest.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<SurfaceNearest, GeometryError> {
        let (x, y, z) = local(self.frame(), p)?;
        let (u, along) = nearest_angle(self.u_domain(), (x, y), tolerance, p)?;
        let slope = self.half_angle().tan();
        let foot = (z + slope * (along - self.radius())) / (1.0 + slope * slope);
        let v = clamp(foot, self.v_domain());
        let distance = distance_to_ring(self.radius_at(v)?, u, v, (x, y, z))?;
        Ok(SurfaceNearest { u, v, distance })
    }
}

impl Sphere {
    /// The point of the sphere nearest to `p`: the longitude as for
    /// [`Circle::nearest_point`], then the latitude as the nearest point of
    /// the meridian circle at that longitude, the angles shifted into their
    /// domains by whole turns.
    ///
    /// On the axis, within the linear tolerance, the longitude is the start
    /// of the domain, and the foot is the pole if the domain reaches a circle
    /// of latitude of a radius at most the tolerance, the sphere's own rule
    /// for an undefined normal.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if `p` is within the linear
    ///   tolerance of the centre, distance exactly the tolerance included;
    ///   or on the axis, with the domain stopping short of the pole, so that a
    ///   whole circle of latitude is as near; or, on a strip, if `p` is
    ///   within the tolerance of the line through the centre at a right angle
    ///   to the plane of the strip's nearest edge meridian, where every
    ///   latitude of that meridian is as near;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<SurfaceNearest, GeometryError> {
        let (x, y, z) = local(self.frame(), p)?;
        let linear = tolerance.linear();
        let on_axis = x.hypot(y) <= linear;
        let (u, along) = if on_axis {
            (self.u_domain().start(), 0.0)
        } else {
            nearest_angle(self.u_domain(), (x, y), tolerance, p)?
        };
        let radius = self.radius();
        let (v, _) = nearest_on_circle(radius, self.v_domain(), (along, z, 0.0), tolerance, p)?;
        if on_axis && radius * v.cos() > linear {
            return Err(GeometryError::AmbiguousNearest { point: p });
        }
        let distance = distance_to_ring(radius * v.cos(), u, radius * v.sin(), (x, y, z))?;
        Ok(SurfaceNearest { u, v, distance })
    }
}

impl Torus {
    /// The point of the torus nearest to `p`: the angle round the ring as for
    /// [`Circle::nearest_point`], which is the same for every section of the
    /// tube since the torus keeps off its axis, then the angle round the tube
    /// as the nearest point of the circle that the tube's section makes at
    /// that angle, each shifted into its domain by whole turns.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if `p` is within the linear
    ///   tolerance of the axis, or of the circle that the centre of the tube
    ///   follows, where every angle round the tube is as near; distance
    ///   exactly the tolerance included in both;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<SurfaceNearest, GeometryError> {
        let (x, y, z) = local(self.frame(), p)?;
        let (u, along) = nearest_angle(self.u_domain(), (x, y), tolerance, p)?;
        let (major, minor) = (self.major_radius(), self.minor_radius());
        let section = (along - major, z, 0.0);
        let (v, _) = nearest_on_circle(minor, self.v_domain(), section, tolerance, p)?;
        let distance = distance_to_ring(major + minor * v.cos(), u, minor * v.sin(), (x, y, z))?;
        Ok(SurfaceNearest { u, v, distance })
    }
}

impl SurfaceNearest {
    /// A result with the given parameters and distance. For code outside this
    /// crate that finds a nearest point itself, since the struct is
    /// `#[non_exhaustive]`.
    pub fn new(u: f64, v: f64, distance: f64) -> Self {
        Self { u, v, distance }
    }
}
