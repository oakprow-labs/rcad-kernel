//! Two planes: one surface, a line or nothing.

use super::Piece;
use super::clip::{Allowance, on_plane, reach};
use crate::curve_surface::finite;
use crate::{Contact, IntersectError};
use geometry::{Plane, Surface};
use numeric::Tolerance;

/// How far the planes are apart if they count as one surface.
pub(super) fn coincidence(
    first: &Plane,
    second: &Plane,
    tolerance: Tolerance,
) -> Result<Option<f64>, IntersectError> {
    for (patch, carrier) in [(first, second), (second, first)] {
        let gap = farthest(patch, carrier)?;
        if tolerance.is_zero(gap) {
            return Ok(Some(gap));
        }
    }
    Ok(None)
}

/// The largest distance from a patch to a plane's carrier, which is at one of
/// the patch's corners.
fn farthest(patch: &Plane, carrier: &Plane) -> Result<f64, IntersectError> {
    let (u, v) = (patch.u_domain(), patch.v_domain());
    let mut worst: f64 = 0.0;
    for u in [u.start(), u.end()] {
        for v in [v.start(), v.end()] {
            let offset = patch.evaluate(u, v)? - carrier.frame().origin();
            worst = worst.max(finite(offset.dot(carrier.frame().z_axis()).abs())?);
        }
    }
    Ok(worst)
}

/// The line where the carriers cross, cut to both patches.
pub(super) fn pieces(
    first: &Plane,
    second: &Plane,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, IntersectError> {
    let (a, b) = (first.frame(), second.frame());
    let cross = a.z_axis().cross(b.z_axis());
    let Ok(direction) = cross.normalized() else {
        return Ok(Vec::new());
    };
    let height = finite((b.origin() - a.origin()).dot(b.z_axis()))?;
    let origin = a.origin() + cross.cross(a.z_axis()) * (height / cross.dot(cross));
    // Planes this near to parallel cross further off than any patch reaches.
    if !origin.is_finite() {
        return Ok(Vec::new());
    }
    let size = reach(first) + reach(second);
    let allowance = Allowance::new(size, cross.length(), tolerance);
    let one = on_plane(first, origin, direction, allowance);
    let two = on_plane(second, origin, direction, allowance);
    Ok(one
        .and(two)
        .piece(origin, direction, Contact::Transversal)
        .into_iter()
        .collect())
}
