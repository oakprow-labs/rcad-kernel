//! Extruded bodies: a planar profile pushed along a vector.

use crate::layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredRing, LayeredSides, LayeredSurface,
    build_layered,
};
use construct::{
    ConstructError, ExtrudedSurface, Extrusion, ParameterMap, Profile, ProfileEdge, extrude_circle,
    extrude_line, extrude_spline,
};
use geometry::{
    Curve, Curve2, Frame, GeometryError, Line, Line2, ParameterRange, Plane, Point2, Point3,
    RigidTransform, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::fmt;
use std::sync::Arc;
use topology::{EdgeGeometry, GeometricError, IdSource};

type SharedCurve = Arc<dyn Curve + Send + Sync>;
type SharedCurve2 = Arc<dyn Curve2 + Send + Sync>;

/// Why a profile was not extruded.
///
/// A variant that a later task lifts stays defined and is no longer returned.
/// Matching on a variant with named fields needs `..`, so that fields can be
/// added.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ExtrudeError {
    /// The profile has holes, which are not built yet. Lifted by P4-23.
    #[non_exhaustive]
    Holes { count: usize },
    /// The vector was refused, or a cap could not be made.
    Construct(ConstructError),
    /// The side that edge `segment` of the profile's outer loop sweeps could
    /// not be made.
    #[non_exhaustive]
    Side {
        segment: usize,
        error: ConstructError,
    },
    /// The faces could not be put together.
    Layered(LayeredError),
    /// The finished body failed [`Body::validate_geometry`]. The entity that the
    /// error names was in that body, which is gone.
    ///
    /// [`Body::validate_geometry`]: topology::Body::validate_geometry
    #[non_exhaustive]
    Invalid { error: GeometricError },
}

impl fmt::Display for ExtrudeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Holes { count } => {
                write!(f, "the profile has {count} holes, which are not supported")
            }
            Self::Construct(error) => error.fmt(f),
            Self::Side { segment, error } => write!(f, "side {segment}: {error}"),
            Self::Layered(error) => error.fmt(f),
            Self::Invalid { error } => write!(f, "the extruded body is not valid: {error}"),
        }
    }
}

impl std::error::Error for ExtrudeError {}

impl From<ConstructError> for ExtrudeError {
    fn from(error: ConstructError) -> Self {
        Self::Construct(error)
    }
}

impl From<GeometryError> for ExtrudeError {
    fn from(error: GeometryError) -> Self {
        Self::Construct(error.into())
    }
}

impl From<LayeredError> for ExtrudeError {
    fn from(error: LayeredError) -> Self {
        Self::Layered(error)
    }
}

/// Pushes `profile` along `vector` and gives the solid it sweeps, with IDs from
/// `ids` and its change report.
///
/// The start cap is on the profile's plane, and the end cap is `vector` away.
/// The vector may point to either side of the plane and be at an angle to it;
/// every face's normal, with its sense, points out of the solid.
///
/// Each edge of the profile's outer loop sweeps one side: a line a `Plane`, a
/// circle or an arc pushed along its axis a `Cylinder`, and anything else a
/// `NurbsSurface`. The edges at both ends are the profile's own curves, except
/// for a circle whose side is a spline. Its edges are then splines too, so that
/// every p-curve is exact. A vector that is off a circle's axis by less than the
/// angular tolerance counts as along it, unless that would put the `Cylinder` off
/// by the linear tolerance or more. The side is then a spline.
///
/// The report's roles are those of [`build_layered`], with one layer. Their
/// request index is the position in `profile.outer().edges()`, also when the
/// profile turned the caller's loop round. `profile.outer().sources()` gives the
/// caller's curve for it.
///
/// # Errors
///
/// In this order:
/// - [`ExtrudeError::Holes`] for a profile with holes;
/// - [`ExtrudeError::Construct`] with `Geometry(InvalidDirection)` for a vector
///   that is zero or not finite, with [`ConstructError::DirectionInProfilePlane`]
///   for one at less than the angular tolerance to the profile's plane, and with
///   `Geometry(ExtentBelowTolerance)` if the caps would be less than the linear
///   tolerance apart, measured square to them (`<`, so a height equal to it is
///   accepted, up to rounding);
/// - [`ExtrudeError::Side`] with what [`extrude_line`], [`extrude_circle`] or
///   [`extrude_spline`] refuses. A side that is a spline cannot be longer than
///   `nurbs::MAX_KNOT`, about 1.049 km. A curved side, a circle's included, gives
///   [`ConstructError::DirectionInProfilePlane`] for a push at so low an angle to
///   the plane that the curve's control points, seen along it, are all less than
///   the linear tolerance from the line through the first control point and the
///   one farthest from it. So does a straight spline pushed almost along itself,
///   when its control points, seen along the push, are all that close to the
///   first one. A side made from a `Line` has no such limit;
/// - [`ExtrudeError::Layered`] if the body has no IDs left;
/// - [`ExtrudeError::Invalid`] if the body fails `validate_geometry` with
///   `tolerance`, such as for a profile that was made with a looser one.
///
/// A profile that crosses itself is not found, here or by `Profile`.
pub fn extrude_solid(
    profile: &Profile,
    vector: Vector3,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, ExtrudeError> {
    let push = Push::new(profile, vector, tolerance)?;
    let [start, end] = push.caps(profile)?;
    let (feet, sides, heads) = push.rings_and_sides(profile)?;
    push.finish(LayeredGeometry::solid(feet, start, sides, heads, end), ids)
}

/// The sides of [`extrude_solid`] without its caps: a sheet that is open at both
/// ends, whose front is the outside of the solid.
///
/// Everything else is as for the solid, errors included.
pub fn extrude_sheet(
    profile: &Profile,
    vector: Vector3,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, ExtrudeError> {
    let push = Push::new(profile, vector, tolerance)?;
    let (feet, sides, heads) = push.rings_and_sides(profile)?;
    push.finish(LayeredGeometry::sheet(feet, sides, heads), ids)
}

/// A vector that was checked against a profile.
struct Push {
    vector: Vector3,
    direction: Vector3,
    length: f64,
    translation: RigidTransform,
    /// Whether the vector points against the profile's normal.
    against_normal: bool,
    tolerance: Tolerance,
}

/// One edge of the profile and what it sweeps.
struct Segment {
    /// At the start and at the end.
    curves: [SharedCurve; 2],
    /// On both caps.
    on_cap: SharedCurve2,
    domain: ParameterRange,
    extrusion: Extrusion,
}

impl Push {
    fn new(profile: &Profile, vector: Vector3, tolerance: Tolerance) -> Result<Self, ExtrudeError> {
        let count = profile.holes().len();
        if count > 0 {
            return Err(ExtrudeError::Holes { count });
        }
        let direction = vector.normalized()?;
        let normal = profile.frame().z_axis();
        let to_plane = normal.dot(direction).abs();
        if to_plane.atan2(normal.cross(direction).length()) < tolerance.angular() {
            return Err(ConstructError::DirectionInProfilePlane.into());
        }
        let height = normal.dot(vector);
        if tolerance.is_zero(height) {
            let extent = height.abs();
            return Err(GeometryError::ExtentBelowTolerance { extent }.into());
        }
        let origin = Point3::new(vector.x, vector.y, vector.z);
        let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
        Ok(Self {
            vector,
            direction,
            length: vector.length(),
            translation: RigidTransform::new(Frame::new(origin, z, x, tolerance)?),
            against_normal: height < 0.0,
            tolerance,
        })
    }

    /// The caps, on the profile's plane and `vector` away. The rings go
    /// anticlockwise about its normal, so the normal points into the stack at
    /// the start and out of it at the end.
    fn caps(&self, profile: &Profile) -> Result<[LayeredSurface; 2], ExtrudeError> {
        let plane = cap(profile, self.tolerance)?;
        let end = plane.moved(&self.translation)?;
        Ok([
            LayeredSurface::new(Arc::new(plane), false),
            LayeredSurface::new(end, true),
        ])
    }

    fn rings_and_sides(
        &self,
        profile: &Profile,
    ) -> Result<(LayeredRing, LayeredSides, LayeredRing), ExtrudeError> {
        let mut segments = Vec::new();
        for (segment, edge) in profile.outer().edges().iter().enumerate() {
            let swept = self.sweep(edge, profile.frame());
            segments.push(swept.map_err(|error| ExtrudeError::Side { segment, error })?);
        }
        let (mut feet, mut near_edges) = (Vec::new(), Vec::new());
        let (mut heads, mut far_edges) = (Vec::new(), Vec::new());
        let (mut uprights, mut sides) = (Vec::new(), Vec::new());
        let before = segments.last().into_iter().chain(&segments);
        for (before, segment) in before.zip(&segments) {
            let [near, far] = &segment.curves;
            let foot = near.evaluate(segment.domain.start())?;
            feet.push(foot);
            heads.push(self.translation.apply_point(foot)?);
            near_edges.push(EdgeGeometry {
                curve: near.clone(),
                along: segment.at(0.0)?,
                against: segment.on_cap.clone(),
            });
            far_edges.push(EdgeGeometry {
                curve: far.clone(),
                along: segment.on_cap.clone(),
                against: segment.at(self.length)?,
            });
            let rise = ParameterRange::new(0.0, self.length)?;
            uprights.push(EdgeGeometry {
                curve: Arc::new(Line::new(foot, self.direction, rise, self.tolerance)?),
                along: before.up(before.domain.end(), rise)?,
                against: segment.up(segment.domain.start(), rise)?,
            });
            // The ring's direction crossed with the push is out of the stack,
            // for a ring that goes anticlockwise seen from the end. That is the
            // surface's normal unless its `v` runs against the push, as on a
            // cylinder pushed against its axis.
            let Extrusion { surface, map, .. } = &segment.extrusion;
            sides.push(LayeredSurface::new(shared(surface), map.scale > 0.0));
        }
        Ok((
            LayeredRing::new(feet, near_edges),
            LayeredSides::new(uprights, sides),
            LayeredRing::new(heads, far_edges),
        ))
    }

    fn sweep(&self, edge: &ProfileEdge, frame: &Frame) -> Result<Segment, ConstructError> {
        let (vector, length, tolerance) = (self.vector, self.length, self.tolerance);
        match edge {
            ProfileEdge::Line { curve, pcurve } => {
                let extrusion = extrude_line(curve, vector, length, tolerance)?;
                self.segment(*curve, *pcurve, extrusion)
            }
            ProfileEdge::Circle { curve, pcurve } => {
                let extrusion = extrude_circle(curve, vector, length, tolerance)?;
                let round = matches!(extrusion.surface, ExtrudedSurface::Cylinder(_));
                if round && extrusion.deviation < tolerance.linear() {
                    return self.segment(*curve, *pcurve, extrusion);
                }
                // The side's parameter is a spline's and not the angle, so the
                // edge and its p-curve on the cap change with it.
                let (curve, pcurve) = NurbsCurve::from_circle_on_plane(curve, frame, tolerance)?;
                let extrusion = extrude_spline(&curve, vector, length, tolerance)?;
                self.segment(curve, pcurve, extrusion)
            }
            ProfileEdge::Spline { curve, pcurve } => {
                let extrusion = extrude_spline(curve, vector, length, tolerance)?;
                self.segment(curve.clone(), pcurve.clone(), extrusion)
            }
        }
    }

    fn segment(
        &self,
        curve: impl Curve + Send + Sync + 'static,
        on_cap: impl Curve2 + Send + Sync + 'static,
        extrusion: Extrusion,
    ) -> Result<Segment, ConstructError> {
        let far = curve.moved(&self.translation)?;
        Ok(Segment {
            domain: curve.domain(),
            curves: [Arc::new(curve), far],
            on_cap: Arc::new(on_cap),
            extrusion,
        })
    }

    /// Builds the body, turns it the right way out and checks it.
    fn finish(
        &self,
        geometry: LayeredGeometry,
        ids: IdSource,
    ) -> Result<LayeredBody, ExtrudeError> {
        let mut built = build_layered(geometry, ids)?;
        // Seen from the end, the rings then go clockwise, so the stack was built
        // inside out.
        if self.against_normal {
            built.invert()?;
        }
        let checked = built.body().validate_geometry(self.tolerance);
        checked.map_err(|error| ExtrudeError::Invalid { error })?;
        Ok(built)
    }
}

impl Segment {
    /// The p-curve on the side of the edge that is `s` along the push.
    fn at(&self, s: f64) -> Result<SharedCurve2, GeometryError> {
        let start = self.extrusion.map.apply(0.0, s);
        straight(start, Vector2::new(1.0, 0.0), self.domain)
    }

    /// The p-curve on the side of the upright that starts at `t` on the edge.
    fn up(&self, t: f64, rise: ParameterRange) -> Result<SharedCurve2, GeometryError> {
        let ParameterMap { shear, scale } = self.extrusion.map;
        straight((t, 0.0), Vector2::new(shear, scale), rise)
    }
}

fn straight(
    (u, v): (f64, f64),
    velocity: Vector2,
    domain: ParameterRange,
) -> Result<SharedCurve2, GeometryError> {
    Ok(Arc::new(Line2::new(Point2::new(u, v), velocity, domain)?))
}

fn shared(surface: &ExtrudedSurface) -> Arc<dyn Surface + Send + Sync> {
    match surface {
        ExtrudedSurface::Plane(plane) => Arc::new(*plane),
        ExtrudedSurface::Cylinder(cylinder) => Arc::new(*cylinder),
        ExtrudedSurface::Spline(spline) => Arc::new(spline.clone()),
    }
}

/// The profile's plane, as large as the outer loop and wider by the linear
/// tolerance, so that rounding leaves no p-curve outside it.
fn cap(profile: &Profile, tolerance: Tolerance) -> Result<Plane, GeometryError> {
    let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    let mut include = |p: Point2, reach: f64| {
        for (k, x) in [p.u, p.v].into_iter().enumerate() {
            low[k] = low[k].min(x - reach);
            high[k] = high[k].max(x + reach);
        }
    };
    for edge in profile.outer().edges() {
        match edge {
            ProfileEdge::Line { pcurve, .. } => {
                let domain = pcurve.domain();
                include(pcurve.evaluate(domain.start())?, 0.0);
                include(pcurve.evaluate(domain.end())?, 0.0);
            }
            ProfileEdge::Circle { pcurve, .. } => include(pcurve.centre(), pcurve.start().length()),
            ProfileEdge::Spline { pcurve, .. } => {
                for &point in pcurve.control_points() {
                    include(point, 0.0);
                }
            }
        }
    }
    let widen = tolerance.linear();
    let side = |k: usize| ParameterRange::new(low[k] - widen, high[k] + widen);
    Plane::new(*profile.frame(), side(0)?, side(1)?, tolerance)
}
