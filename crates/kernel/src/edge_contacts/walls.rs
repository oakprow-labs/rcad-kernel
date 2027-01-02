//! When two walls are on one cylinder.

use crate::LocateError;
use crate::locate::boundary_of;
use geometry::{Circle, Curve, Cylinder, Ellipse, Frame, Line};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::f64::consts::{PI, TAU};
use topology::{Body, Face, Handle};

/// Whether two walls that leave a contact the same way are one surface: over the
/// heights that both have, taken along the first's axis, their cylinders are
/// strictly less than the tolerance apart. Walls that share no height are not,
/// nor are those with an edge whose heights are not known (see [`heights_of`]).
pub(super) fn walls_are_one(
    faces: [(&Body, Handle<Face>); 2],
    [first, second]: [&Cylinder; 2],
    tolerance: Tolerance,
) -> Result<bool, LocateError> {
    let axis = first.frame();
    let [one, two] = faces;
    let spans = [span(one.0, one.1, axis)?, span(two.0, two.1, axis)?];
    let [Some(a), Some(b)] = spans else {
        return Ok(false);
    };
    let heights = [a[0].max(b[0]), a[1].min(b[1])];
    Ok(heights[0] < heights[1] && walls_apart(first, second, heights) < tolerance.linear())
}

/// [`walls_are_one`] for a face of each operand. `false` if either is no wall.
pub(crate) fn one_wall(
    bodies: [&Body; 2],
    faces: [Handle<Face>; 2],
    tolerance: Tolerance,
) -> Result<bool, LocateError> {
    let mut walls = Vec::with_capacity(2);
    for (body, face) in bodies.into_iter().zip(faces) {
        walls.push(
            body.faces()
                .get(face)?
                .surface()
                .as_any()
                .downcast_ref::<Cylinder>(),
        );
    }
    let [Some(first), Some(second)] = walls[..] else {
        return Ok(false);
    };
    let faces = [(bodies[0], faces[0]), (bodies[1], faces[1])];
    walls_are_one(faces, [first, second], tolerance)
}

/// How far two cylinders are from being one between two heights along the
/// first's axis: the difference of the radii, and the larger distance between
/// the axes at the two ends, which no place between them passes. It is taken
/// over the whole turn, also for a wall that goes round a part of it.
pub(super) fn walls_apart(first: &Cylinder, second: &Cylinder, heights: [f64; 2]) -> f64 {
    let [one, two] = [first.frame(), second.frame()];
    let [low, high] = heights.map(|height| {
        let at = one.origin() + one.z_axis() * height;
        (at - two.origin()).cross(two.z_axis()).length()
    });
    (first.radius() - second.radius()).abs() + low.max(high)
}

/// The lowest and the highest place of the edges around a face, along the z axis
/// of `axis` from its origin. `None` if that of an edge is not known.
pub(super) fn span(
    body: &Body,
    face: Handle<Face>,
    axis: &Frame,
) -> Result<Option<[f64; 2]>, LocateError> {
    let mut all = [f64::INFINITY, f64::NEG_INFINITY];
    for halfedge in boundary_of(body, face)?.halfedges {
        let edge = body.halfedges().get(halfedge)?.edge();
        let Some([low, high]) = heights_of(body.edges().get(edge)?.curve(), axis)? else {
            return Ok(None);
        };
        all = [all[0].min(low), all[1].max(high)];
    }
    Ok(Some(all))
}

/// The lowest and the highest place of a curve, as in [`span`]. A spline is
/// inside the span of its control points, which can reach further. `None` for a
/// kind of curve that is none of the kernel's own.
pub(super) fn heights_of(
    curve: &(dyn Curve + Send + Sync),
    axis: &Frame,
) -> Result<Option<[f64; 2]>, LocateError> {
    let up = axis.z_axis();
    let any = curve.as_any();
    let domain = curve.domain();
    let mut places = Vec::new();
    if let Some(spline) = any.downcast_ref::<NurbsCurve>() {
        places.extend(spline.control_points());
    } else {
        places.extend([
            curve.evaluate(domain.start())?,
            curve.evaluate(domain.end())?,
        ]);
    }
    let mut heights: Vec<f64> = places
        .into_iter()
        .map(|at| (at - axis.origin()).dot(up))
        .collect();
    let round = if let Some(circle) = any.downcast_ref::<Circle>() {
        Some((circle.frame(), [circle.radius(); 2]))
    } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
        Some((ellipse.frame(), [ellipse.x_radius(), ellipse.y_radius()]))
    } else if any.is::<Line>() || any.is::<NurbsCurve>() {
        None
    } else {
        return Ok(None);
    };
    if let Some((frame, [along_x, along_y])) = round {
        // The height is the centre's, and a cosine and a sine of the parameter.
        let (cos, sin) = (
            along_x * frame.x_axis().dot(up),
            along_y * frame.y_axis().dot(up),
        );
        let centre = (frame.origin() - axis.origin()).dot(up);
        let (top, rise) = (sin.atan2(cos), cos.hypot(sin));
        for (turn, height) in [(top, centre + rise), (top + PI, centre - rise)] {
            if (turn - domain.start()).rem_euclid(TAU) <= domain.length() {
                heights.push(height);
            }
        }
    }
    let none = [f64::INFINITY, f64::NEG_INFINITY];
    let wider = |[low, high]: [f64; 2], height: f64| [low.min(height), high.max(height)];
    Ok(Some(heights.into_iter().fold(none, wider)))
}
