//! What intersecting two surfaces returns.
//!
//! The values here are plain records. Nothing in this module checks that a
//! record is true: the intersection functions are to return true ones, and a
//! checker in the tests compares them with the surfaces. Every enum, struct
//! and struct-like variant is `#[non_exhaustive]`, so a field can be added
//! later without breaking a caller; outside this crate that means the
//! constructors below, and `..` in a match.

use geometry::{Curve, Curve2, Point2, Point3};
use std::fmt;
use std::sync::Arc;

/// How the first surface's normal lies against the second's along a
/// coincident pair, each being the surface's own normal and not a face's.
///
/// A face whose `same_sense` is false has the opposite normal of its
/// surface, so the faces' facing is this one flipped for each such face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Facing {
    /// The normals point the same way.
    Same,
    /// The normals point opposite ways.
    Opposite,
}

/// Whether two shapes cross or only touch where they meet: two surfaces along
/// a curve, a curve and a surface at a point, or two curves of one surface at a
/// point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Contact {
    /// The shapes cross: each is on both sides of the other.
    Transversal,
    /// The shapes touch and stay on one side of each other (a plane tangent
    /// to a cylinder, a line grazing one).
    Tangent,
}

/// What kind of point an [`IntersectionPoint`] is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PointKind {
    /// The surfaces meet at this point alone: on no returned curve.
    Isolated,
    /// Two branches of the result meet here: it is on at least two entries
    /// of [`IntersectionPoint::on_curves`], which may be one curve twice.
    Crossing,
}

/// A parameter of one of the curves of a result.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct CurveParameter {
    /// The position of the curve in [`SurfaceIntersection::curves`].
    pub curve: usize,
    /// The parameter, in the curve's domain.
    pub parameter: f64,
}

impl CurveParameter {
    /// The parameter `parameter` of curve number `curve`.
    pub fn new(curve: usize, parameter: f64) -> Self {
        Self { curve, parameter }
    }
}

/// One curve where two surfaces meet, with its p-curve on each surface.
///
/// The p-curves share the curve's parameter and domain, so the surface at
/// `pcurve_first(t)` is the curve at `t`. A p-curve may run past the end of
/// a periodic `u` domain (a cylinder's seam) instead of being cut there;
/// whoever reads it takes `u` modulo the period.
#[derive(Clone)]
#[non_exhaustive]
pub struct IntersectionCurve {
    /// The curve in space.
    pub curve: Arc<dyn Curve + Send + Sync>,
    /// The curve in the first surface's parameters.
    pub pcurve_first: Arc<dyn Curve2 + Send + Sync>,
    /// The curve in the second surface's parameters.
    pub pcurve_second: Arc<dyn Curve2 + Send + Sync>,
    /// An upper bound, in millimetres, on how far the curve is from either
    /// surface and the surface at either p-curve is from the curve: `0.0`
    /// for a closed form of a curve that is on the surfaces up to rounding.
    pub error: f64,
    /// Whether the curve's end is its start.
    pub closed: bool,
    /// Whether the surfaces cross or touch along it.
    pub contact: Contact,
}

impl IntersectionCurve {
    /// A transversal curve with the given p-curves, error and closedness.
    /// Nothing is checked.
    pub fn new(
        curve: Arc<dyn Curve + Send + Sync>,
        pcurve_first: Arc<dyn Curve2 + Send + Sync>,
        pcurve_second: Arc<dyn Curve2 + Send + Sync>,
        error: f64,
        closed: bool,
    ) -> Self {
        Self {
            curve,
            pcurve_first,
            pcurve_second,
            error,
            closed,
            contact: Contact::Transversal,
        }
    }

    /// The same curve with its contact set.
    #[must_use]
    pub fn with_contact(mut self, contact: Contact) -> Self {
        self.contact = contact;
        self
    }
}

impl fmt::Debug for IntersectionCurve {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("IntersectionCurve")
            .field("curve_domain", &self.curve.domain())
            .field("error", &self.error)
            .field("closed", &self.closed)
            .field("contact", &self.contact)
            .finish_non_exhaustive()
    }
}

/// A point where two surfaces meet, alone or where curves cross.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct IntersectionPoint {
    /// The point in space.
    pub point: Point3,
    /// The point in the first surface's parameters.
    pub uv_first: Point2,
    /// The point in the second surface's parameters.
    pub uv_second: Point2,
    /// Alone, or where branches meet.
    pub kind: PointKind,
    /// The curves through the point, with the parameter on each; empty for
    /// an isolated point.
    pub on_curves: Vec<CurveParameter>,
}

impl IntersectionPoint {
    /// A point on no curve. Nothing is checked.
    pub fn isolated(point: Point3, uv_first: Point2, uv_second: Point2) -> Self {
        Self {
            point,
            uv_first,
            uv_second,
            kind: PointKind::Isolated,
            on_curves: Vec::new(),
        }
    }

    /// A point where the listed curves meet. Nothing is checked.
    pub fn crossing(
        point: Point3,
        uv_first: Point2,
        uv_second: Point2,
        on_curves: Vec<CurveParameter>,
    ) -> Self {
        Self {
            point,
            uv_first,
            uv_second,
            kind: PointKind::Crossing,
            on_curves,
        }
    }
}

/// What intersecting two surfaces returns.
///
/// The surfaces are taken as the patches their domains cover. Curves and
/// points lie inside both domains; where a patch is only part of its
/// carrier, an overlap of the carriers is [`Coincident`](Self::Coincident)
/// and the part of it both patches share is for the face operations to find.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum SurfaceIntersection {
    /// The surfaces do not meet.
    Empty,
    /// The surfaces are the same surface, to within `deviation`.
    #[non_exhaustive]
    Coincident {
        /// How the normals lie against each other.
        facing: Facing,
        /// The largest distance, in millimetres, between the first surface
        /// and the second's carrier; `0.0` for an exact match. Where only
        /// the second surface lies within the tolerance of the first's
        /// carrier, as a small patch on a large one does, it is that
        /// distance instead.
        deviation: f64,
    },
    /// The surfaces meet in curves, points, or both: at least one of the
    /// two lists is not empty.
    #[non_exhaustive]
    Found {
        /// The curves, in no fixed order.
        curves: Vec<IntersectionCurve>,
        /// The isolated points and the crossings of the curves.
        points: Vec<IntersectionPoint>,
    },
}

impl SurfaceIntersection {
    /// `Empty` if both lists are empty, and `Found` otherwise.
    pub fn from_parts(curves: Vec<IntersectionCurve>, points: Vec<IntersectionPoint>) -> Self {
        if curves.is_empty() && points.is_empty() {
            Self::Empty
        } else {
            Self::Found { curves, points }
        }
    }

    /// The same surface, with the normals lying as `facing` says.
    pub fn coincident(facing: Facing, deviation: f64) -> Self {
        Self::Coincident { facing, deviation }
    }

    /// The curves; none unless the result is `Found`.
    pub fn curves(&self) -> &[IntersectionCurve] {
        match self {
            Self::Found { curves, .. } => curves,
            _ => &[],
        }
    }

    /// The points; none unless the result is `Found`.
    pub fn points(&self) -> &[IntersectionPoint] {
        match self {
            Self::Found { points, .. } => points,
            _ => &[],
        }
    }

    /// Whether the surfaces do not meet.
    pub fn is_empty(&self) -> bool {
        matches!(self, Self::Empty)
    }
}
