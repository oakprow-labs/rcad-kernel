//! A plane along the axis of a cylinder: two lines, a touching line or
//! nothing.

use super::Piece;
use super::clip::{Span, on_plane};
use crate::curve_surface::{finite, shift_into};
use crate::{Contact, IntersectError};
use geometry::{Cylinder, Plane, Surface};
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
    if !tolerance.is_zero(lean * heights.length()) {
        return Err(IntersectError::UnsupportedSurface);
    }
    let across = normal - axis * lean;
    let slope = across.length();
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
    let (offsets, contact) = if tolerance.is_zero(gap) {
        let halfway = towards * (radius + gap / 2.0);
        (vec![halfway], Contact::Tangent)
    } else {
        let along = towards * distance;
        let aside = side * ((radius - distance) * (radius + distance)).sqrt();
        (vec![along + aside, along - aside], Contact::Transversal)
    };
    let mut pieces = Vec::new();
    for offset in offsets {
        let angle = offset.dot(round.y_axis()).atan2(offset.dot(round.x_axis()));
        if shift_into(angle, cylinder.u_domain()).is_none() {
            continue;
        }
        let origin = round.origin() + offset;
        let span = on_plane(plane, origin, axis).and(Span::over(heights));
        pieces.extend(span.piece(origin, axis, contact));
    }
    Ok(pieces)
}
