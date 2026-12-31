//! Faces that touch along a line (docs/plan.md P5-41). Planes and cylinders are
//! judged on their carriers, over the heights of their patches, and only the
//! tolerance of the call counts.

use geometry::{Point3, Surface};
use numeric::Tolerance;
use topology::{Body, Face, Handle};

/// Two faces that touch along a line.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
#[cfg_attr(not(test), expect(dead_code))]
pub(crate) struct Touch {
    /// The line, at both ends of the heights that the two share.
    pub(crate) line: [Point3; 2],
    /// Whether each face is outside the solid of the other beside the line.
    pub(crate) outside: [bool; 2],
    /// How far to each side of the line, round the thinner cylinder, the two
    /// stay within the tolerance.
    pub(crate) band: f64,
}

/// A surface, and whether its normal points out of the solid.
pub(crate) type Side<'a> = (&'a dyn Surface, bool);

pub(crate) fn touch(_faces: [Side; 2], _tolerance: Tolerance) -> Option<Touch> {
    None
}

/// The touch with `face` of the first of `faces`, those beside an edge, that
/// touches it.
pub(crate) fn beside(
    _body: &Body,
    _faces: impl IntoIterator<Item = Handle<Face>>,
    _other: &Body,
    _face: Handle<Face>,
    _tolerance: Tolerance,
) -> Option<Touch> {
    None
}

#[cfg(test)]
mod tests;
