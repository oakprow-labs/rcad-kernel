//! A plane along the axis of a cylinder: two lines, a touching line or
//! nothing.

use super::clip::{Allowance, Span, farthest, on_plane, reach, rounding};
use super::{Piece, turned_by};
use crate::curve_surface::{finite, shift_into};
use crate::{Contact, IntersectError};
use geometry::{Cylinder, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;

pub(super) fn pieces(
    plane: &Plane,
    cylinder: &Cylinder,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, IntersectError> {
    let (flat, round) = (plane.frame(), cylinder.frame());
    let (normal, axis) = (flat.z_axis(), round.z_axis());
    let heights = cylinder.v_domain();
    // How much the plane's distance from the axis changes per millimetre.
    let lean = normal.dot(axis);
    let across = normal - axis * lean;
    let slope = across.length();
    // A cylinder shorter than the tolerance has no direction to lie along,
    // and a plane that leans more than it lies along is not along it either.
    if tolerance.is_zero(heights.length())
        || !tolerance.is_zero(lean * heights.length())
        || slope <= lean.abs()
    {
        return Err(IntersectError::UnsupportedSurface);
    }
    let middle = round.origin() + axis * (heights.start() + heights.length() / 2.0);
    let height = finite((middle - flat.origin()).dot(normal))?;
    let radius = cylinder.radius();
    let distance = height.abs() / slope;
    let gap = distance - radius;
    if gap >= tolerance.linear() {
        return Ok(Vec::new());
    }
    // From the axis towards the plane, and square to that in the section.
    let towards = across * (-height.signum() / slope);
    let side = axis.cross(towards);
    let size = reach(plane)
        + (round.origin() - Point3::new(0.0, 0.0, 0.0)).length()
        + radius
        + farthest(heights);
    let turn = cylinder.u_domain();
    // The part inside both patches of the line at `offset` from the axis.
    // `sine` is that of the angle at which the section's circle crosses the
    // plane there: rounding moves the lines of a shallow cut further.
    let cut = |offset: Vector3, contact, sine| {
        let allowance = Allowance::new(size, sine, tolerance);
        let angle = offset.dot(round.y_axis()).atan2(offset.dot(round.x_axis()));
        let on_edge = [turn.start(), turn.end()]
            .iter()
            .any(|&end| turned_by(angle, end) <= allowance.length / radius);
        if shift_into(angle, turn).is_none() && !on_edge {
            return None;
        }
        let origin = round.origin() + offset;
        let span = on_plane(plane, origin, axis, allowance).and(Span::over(heights));
        span.piece(origin, axis, contact)
    };
    // Half the distance between the lines of a cut, 0 if there is no cut.
    let half = ((radius - distance) * (radius + distance)).max(0.0).sqrt();
    let crossings = || -> Vec<Piece> {
        [half, -half]
            .into_iter()
            .filter_map(|aside| {
                let offset = towards * distance + side * aside;
                cut(offset, Contact::Transversal, half / radius)
            })
            .collect()
    };
    if !tolerance.is_zero(gap) {
        return Ok(crossings());
    }
    let touching = cut(towards * (radius + gap / 2.0), Contact::Tangent, 1.0);
    // A cut no deeper than the distances round by is none, and lines of a cut
    // that are less than the tolerance from the touching line are that line.
    if -gap <= rounding(size) || tolerance.is_zero(half) {
        return Ok(touching.into_iter().collect());
    }
    // Further off, the touching line stands for them only where it is inside
    // wherever they are.
    let lines = crossings();
    let stands = |line: &Piece| {
        touching.as_ref().is_some_and(|touching| {
            let beyond = (touching.from - line.from).max(line.to - touching.to);
            beyond < tolerance.linear()
        })
    };
    Ok(if lines.iter().all(stands) {
        touching.into_iter().collect()
    } else {
        lines
    })
}
