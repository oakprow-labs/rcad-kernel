//! A plane along the axis of a cylinder: two lines, a touching line or
//! nothing.

use super::clip::{Allowance, Span, farthest, on_plane, reach};
use super::{Piece, turned_by};
use crate::curve_surface::{finite, shift_into};
use crate::{Contact, IntersectError};
use geometry::{Cylinder, Plane, Point3, Surface};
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
    // `sine` is that of the angle at which the section's circle crosses the
    // plane: rounding moves the lines of a shallow cut further.
    let (offsets, contact, sine) = if tolerance.is_zero(gap) {
        let halfway = towards * (radius + gap / 2.0);
        (vec![halfway], Contact::Tangent, 1.0)
    } else {
        let along = towards * distance;
        let half = ((radius - distance) * (radius + distance)).sqrt();
        let aside = side * half;
        let offsets = vec![along + aside, along - aside];
        (offsets, Contact::Transversal, half / radius)
    };
    let size = reach(plane)
        + (round.origin() - Point3::new(0.0, 0.0, 0.0)).length()
        + radius
        + farthest(heights);
    let allowance = Allowance::new(size, sine, tolerance);
    let turn = cylinder.u_domain();
    let mut pieces = Vec::new();
    for offset in offsets {
        let angle = offset.dot(round.y_axis()).atan2(offset.dot(round.x_axis()));
        let on_edge = [turn.start(), turn.end()]
            .iter()
            .any(|&end| turned_by(angle, end) <= allowance.length / radius);
        if shift_into(angle, turn).is_none() && !on_edge {
            continue;
        }
        let origin = round.origin() + offset;
        let span = on_plane(plane, origin, axis, allowance).and(Span::over(heights));
        pieces.extend(span.piece(origin, axis, contact));
    }
    Ok(pieces)
}
