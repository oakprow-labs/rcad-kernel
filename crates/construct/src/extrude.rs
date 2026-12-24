use crate::{ConstructError, ExtrudedSurface, Extrusion, ParameterMap};
use geometry::{
    Circle, Curve, Cylinder, Frame, GeometryError, Line, ParameterRange, Plane, Point3, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};

/// The unit direction, and the length checked: direction first, then length.
fn check(direction: Vector3, length: f64, tolerance: Tolerance) -> Result<Vector3, ConstructError> {
    let direction = direction.normalized()?;
    if !length.is_finite() || length <= 0.0 {
        return Err(ConstructError::InvalidLength { length });
    }
    if tolerance.is_zero(length) {
        return Err(GeometryError::ExtentBelowTolerance { extent: length }.into());
    }
    Ok(direction)
}

/// Angle between two directions, accurate near 0 and pi.
fn angle(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

/// The range from `0` to `end`, whichever way round.
fn between_zero_and(end: f64) -> Result<ParameterRange, ConstructError> {
    Ok(ParameterRange::new(end.min(0.0), end.max(0.0))?)
}

/// Pushes `line` by `length` millimetres along `direction`, whose own length
/// is ignored, and gives the plane the push sweeps.
///
/// The plane has the line's origin, its `x` axis is the line's direction and
/// its normal is `line direction x push direction`. A push that is not
/// perpendicular to the line sweeps a parallelogram; the plane's `u` domain is
/// widened to hold it, and the returned [`ParameterMap`] carries the shear.
///
/// # Errors
///
/// In this order: `Geometry(InvalidDirection)` for a direction that is zero or
/// not finite; [`ConstructError::InvalidLength`] for a length that is NaN,
/// infinite, zero or negative; `Geometry(ExtentBelowTolerance)` for a length
/// under the linear tolerance; [`ConstructError::DirectionInProfilePlane`] for
/// a direction along or against the line, within the angular tolerance; then
/// whatever building the plane refuses, such as a side thinner than the
/// linear tolerance.
pub fn extrude_line(
    line: &Line,
    direction: Vector3,
    length: f64,
    tolerance: Tolerance,
) -> Result<Extrusion, ConstructError> {
    let e = check(direction, length, tolerance)?;
    let d = line.direction();
    if tolerance.is_parallel(angle(d, e)) {
        return Err(ConstructError::DirectionInProfilePlane);
    }
    // Where `e` is nearly along `d` the cross product has lost digits and leans
    // towards `d`. `Frame` would keep it and turn the x axis off the line.
    let normal = d.cross(e).normalized()?;
    let normal = normal - d * normal.dot(d);
    let frame = Frame::new(line.origin(), normal, d, tolerance)?;
    let map = ParameterMap {
        shear: e.dot(frame.x_axis()),
        scale: e.dot(frame.y_axis()),
    };
    let domain = line.domain();
    let (u_start, _) = map.apply(domain.start(), length);
    let (u_end, v_end) = map.apply(domain.end(), length);
    let plane = Plane::new(
        frame,
        ParameterRange::new(domain.start().min(u_start), domain.end().max(u_end))?,
        ParameterRange::new(0.0, v_end)?,
        tolerance,
    )?;
    Ok(Extrusion {
        surface: ExtrudedSurface::Plane(plane),
        map,
        deviation: 0.0,
    })
}

/// Pushes `circle` by `length` millimetres along `direction`, whose own length
/// is ignored.
///
/// A direction within the angular tolerance of the circle's axis, either way,
/// gives a [`Cylinder`] with the circle's own frame, radius and domain. `v` runs
/// from 0 to `scale * length`, below 0 when the push is against the axis, and
/// the frame is not flipped. The sideways error of taking the direction as the
/// axis is returned as `deviation`. Any other direction gives a spline surface
/// from [`NurbsCurve::from_circle`], whose `u` is the spline's parameter, not
/// the angle (see `nurbs::AngleMap`).
///
/// # Errors
///
/// The first three as for [`extrude_line`]; then
/// [`ConstructError::DirectionInProfilePlane`] for a direction within the
/// angular tolerance of the circle's plane or, when the circle becomes a spline,
/// for one that makes a flat surface (see [`extrude_spline`]); then whatever
/// building refuses, such as `Nurbs(Overflow)` for a circle too large to be a
/// spline.
pub fn extrude_circle(
    circle: &Circle,
    direction: Vector3,
    length: f64,
    tolerance: Tolerance,
) -> Result<Extrusion, ConstructError> {
    let e = check(direction, length, tolerance)?;
    let z = circle.frame().z_axis();
    // The angle between the direction and the circle's plane.
    if z.dot(e).abs().atan2(z.cross(e).length()) < tolerance.angular() {
        return Err(ConstructError::DirectionInProfilePlane);
    }
    if tolerance.is_parallel(angle(z, e)) {
        let map = ParameterMap {
            shear: 0.0,
            scale: e.dot(z),
        };
        let (_, v_end) = map.apply(0.0, length);
        let cylinder = Cylinder::new(
            *circle.frame(),
            circle.radius(),
            circle.domain(),
            between_zero_and(v_end)?,
            tolerance,
        )?;
        return Ok(Extrusion {
            surface: ExtrudedSurface::Cylinder(cylinder),
            map,
            deviation: length * z.cross(e).length(),
        });
    }
    spline_surface(&NurbsCurve::from_circle(circle)?, e, length, tolerance)
}

/// Pushes `curve` by `length` millimetres along `direction`, whose own length
/// is ignored, and gives the spline surface `S(u, v) = C(u) + v e`, with the
/// curve's knots in `u`, degree 1 in `v` over `[0, length]`, and the curve's
/// weights in both rows. A spline stays a spline even when it is straight or
/// circular.
///
/// # Errors
///
/// The first three as for [`extrude_line`]; then
/// [`ConstructError::DirectionInProfilePlane`] when the control points, seen
/// along the direction, are all less than the linear tolerance from the line
/// through the first control point and the one farthest from it; then
/// `Nurbs(KnotOutOfRange)` for a length over `nurbs::MAX_KNOT`.
///
/// A curve that is itself straight sweeps a strip and is accepted, unless it is
/// pushed along itself: its control points, seen along the direction, are then
/// all less than the linear tolerance from the first one.
pub fn extrude_spline(
    curve: &NurbsCurve,
    direction: Vector3,
    length: f64,
    tolerance: Tolerance,
) -> Result<Extrusion, ConstructError> {
    let e = check(direction, length, tolerance)?;
    spline_surface(curve, e, length, tolerance)
}

/// Whether the extrusion would be flat and fold onto the profile's plane: the
/// control points, seen along `e`, are all less than the linear tolerance from
/// the line through the first control point and the one farthest from it. A
/// profile that is itself straight is an ordinary strip, unless `e` is along it.
fn lies_in_a_plane_along(points: &[Point3], e: Vector3, tolerance: Tolerance) -> bool {
    let Some(&first) = points.first() else {
        return false;
    };
    let offsets: Vec<Vector3> = points.iter().map(|&p| p - first).collect();
    let seen: Vec<Vector3> = offsets.iter().map(|&d| d - e * d.dot(e)).collect();
    let (seen_reach, seen_width) = reach_and_width(&seen);
    if seen_width >= tolerance.linear() {
        return false;
    }
    // Along the direction itself, or in a plane that holds it.
    seen_reach < tolerance.linear() || reach_and_width(&offsets).1 >= tolerance.linear()
}

/// The distance of the farthest vector from the origin, and the largest
/// distance of any vector from the line through that farthest one.
fn reach_and_width(vectors: &[Vector3]) -> (f64, f64) {
    let mut far = Vector3::new(0.0, 0.0, 0.0);
    let mut reach = 0.0;
    for &q in vectors {
        let l = q.length();
        if l > reach {
            far = q;
            reach = l;
        }
    }
    if reach == 0.0 {
        return (0.0, 0.0);
    }
    let axis = far * (1.0 / reach);
    let width = vectors
        .iter()
        .map(|&q| q.cross(axis).length())
        .fold(0.0, f64::max);
    (reach, width)
}

/// `C(u) + v e` for `v` in `[0, length]`: the curve's knots in `u`, and two
/// control points in `v`.
fn spline_surface(
    curve: &NurbsCurve,
    e: Vector3,
    length: f64,
    tolerance: Tolerance,
) -> Result<Extrusion, ConstructError> {
    if lies_in_a_plane_along(curve.control_points(), e, tolerance) {
        return Err(ConstructError::DirectionInProfilePlane);
    }
    let v_knots = KnotVector::new(1, vec![0.0, 0.0, length, length])?;
    let offset = e * length;
    let mut points = Vec::with_capacity(2 * curve.control_points().len());
    let mut weights = Vec::with_capacity(points.capacity());
    for (&p, &w) in curve.control_points().iter().zip(curve.weights()) {
        points.extend([p, p + offset]);
        weights.extend([w, w]);
    }
    let surface = NurbsSurface::new(curve.knots().clone(), v_knots, points, weights)?;
    Ok(Extrusion {
        surface: ExtrudedSurface::Spline(surface),
        map: ParameterMap {
            shear: 0.0,
            scale: 1.0,
        },
        deviation: 0.0,
    })
}
