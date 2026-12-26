//! Extruded bodies: a planar profile, with any holes, pushed along a vector.

use crate::layered::{LayeredBody, LayeredError, LayeredGeometry, LayeredSurface};
use crate::moved_profile::{Motion, Segment, SharedCurve, straight};
use construct::{
    ConstructError, ExtrudedSurface, Extrusion, ParameterMap, Profile, ProfileEdge, ProfileLoop,
    extrude_circle, extrude_line, extrude_spline,
};
use geometry::{
    Curve, Curve2, Frame, GeometryError, Line, ParameterRange, Point3, RigidTransform, Surface,
    Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::fmt;
use std::sync::Arc;
use topology::{GeometricError, IdSource};

/// Why a profile was not extruded.
///
/// A variant that a later task lifts stays defined and is no longer returned.
/// Matching on a variant with named fields needs `..`, so that fields can be
/// added.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ExtrudeError {
    /// The profile has holes, which were not built at first. No longer returned.
    #[non_exhaustive]
    Holes { count: usize },
    /// The vector was refused, or a cap could not be made.
    Construct(ConstructError),
    /// The side that edge `segment` of the profile sweeps could not be made. The
    /// edges are counted as in the report: those of the outer loop, and after them
    /// those of each hole in turn.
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
/// every face's normal, with its sense, points out of the solid. Each hole of the
/// profile is a tunnel from cap to cap, and its walls face into the tunnel.
///
/// Each edge of the profile sweeps one side: a line a `Plane`, a
/// circle or an arc pushed along its axis a `Cylinder`, and anything else a
/// `NurbsSurface`. The edges at both ends are the profile's own curves, except
/// for a circle whose side is a spline. Its edges are then splines too, so that
/// every p-curve is exact. A vector that is off a circle's axis by less than the
/// angular tolerance counts as along it, unless that would put the `Cylinder` off
/// by the linear tolerance or more. The side is then a spline.
///
/// The report's roles are those of [`build_layered`](crate::build_layered), with
/// one layer. Their request index is the position in `profile.outer().edges()`,
/// also when the profile turned the caller's loop round. The edges of the holes are
/// counted on from there, hole by hole in the order of `profile.holes()`. The
/// loop's `sources()` gives the caller's curve for each.
///
/// # Errors
///
/// In this order:
/// - [`ExtrudeError::Construct`] with `Geometry(InvalidDirection)` for a vector
///   that is zero or not finite, with [`ConstructError::DirectionInProfilePlane`]
///   for one at less than the angular tolerance to the profile's plane, and with
///   `Geometry(ExtentBelowTolerance)` if the caps would be less than the linear
///   tolerance apart, measured square to them (`<`, so a height equal to it is
///   accepted, up to rounding);
/// - [`ExtrudeError::Side`] for the first edge that [`extrude_line`],
///   [`extrude_circle`] or [`extrude_spline`] refuses. A side that is a spline
///   cannot be longer than `nurbs::MAX_KNOT`, about 1.049 km. A curved side, a
///   circle's included, gives [`ConstructError::DirectionInProfilePlane`] for a
///   push at so low an angle to the plane that the curve's control points, seen
///   along it, are all less than the linear tolerance from the line through the
///   first control point and the one farthest from it. So does a straight spline
///   pushed almost along itself, when its control points, seen along the push, are
///   all that close to the first one. A side made from a `Line` has no such limit;
/// - [`ExtrudeError::Layered`] if the body has no IDs left;
/// - [`ExtrudeError::Invalid`] if the body fails `validate_geometry` with
///   `tolerance`, such as for a profile that was made with a looser one.
///
/// [`ExtrudeError::Holes`] is no longer returned.
///
/// A profile that crosses itself is not found, here or by `Profile`. Nor, in
/// general, is a hole that meets the outer loop or another hole, or that is not
/// inside the outer loop.
pub fn extrude_solid(
    profile: &Profile,
    vector: Vector3,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, ExtrudeError> {
    let push = Push::new(profile, vector, tolerance)?;
    let (outer, holes) = push.segments(profile)?;
    let caps = push.motion.caps(profile)?;
    let geometry = push.motion.solid(caps, &outer, |_, foot| push.up(foot))?;
    push.finish(geometry, &holes, ids)
}

/// The sides of [`extrude_solid`] without its caps: a sheet that is open at both
/// ends, whose front is the outside of the solid. A profile with holes gives one
/// sheet body with an open shell for each loop: the outer one first, and then the
/// holes in their order.
///
/// Everything else is as for the solid, errors included.
pub fn extrude_sheet(
    profile: &Profile,
    vector: Vector3,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, ExtrudeError> {
    let push = Push::new(profile, vector, tolerance)?;
    let (outer, holes) = push.segments(profile)?;
    let geometry = push.motion.sheet(&outer, |_, foot| push.up(foot))?;
    push.finish(geometry, &holes, ids)
}

/// A vector that was checked against a profile.
struct Push {
    vector: Vector3,
    direction: Vector3,
    /// From 0 to the vector's length.
    rise: ParameterRange,
    motion: Motion,
}

impl Push {
    fn new(profile: &Profile, vector: Vector3, tolerance: Tolerance) -> Result<Self, ExtrudeError> {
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
            rise: ParameterRange::new(0.0, vector.length())?,
            motion: Motion {
                transform: RigidTransform::new(Frame::new(origin, z, x, tolerance)?),
                against_normal: height < 0.0,
                tolerance,
            },
        })
    }

    /// What the outer loop sweeps, and each hole.
    fn segments(
        &self,
        profile: &Profile,
    ) -> Result<(Vec<Segment>, Vec<Vec<Segment>>), ExtrudeError> {
        let mut count = 0..;
        let mut sweep = |bound: &ProfileLoop| -> Result<Vec<Segment>, ExtrudeError> {
            let edges = bound.edges().iter().zip(&mut count);
            edges
                .map(|(edge, segment)| {
                    let swept = self.sweep(edge, profile.frame());
                    swept.map_err(|error| ExtrudeError::Side { segment, error })
                })
                .collect()
        };
        let outer = sweep(profile.outer())?;
        let holes: Result<_, _> = profile.holes().iter().map(sweep).collect();
        Ok((outer, holes?))
    }

    fn sweep(&self, edge: &ProfileEdge, frame: &Frame) -> Result<Segment, ConstructError> {
        let (vector, length, tolerance) = (self.vector, self.rise.end(), self.motion.tolerance);
        match edge {
            ProfileEdge::Line { curve, pcurve } => {
                let extrusion = extrude_line(curve, vector, length, tolerance)?;
                self.segment(*curve, *pcurve, &extrusion)
            }
            ProfileEdge::Circle { curve, pcurve } => {
                let extrusion = extrude_circle(curve, vector, length, tolerance)?;
                let round = matches!(extrusion.surface, ExtrudedSurface::Cylinder(_));
                if round && extrusion.deviation < tolerance.linear() {
                    return self.segment(*curve, *pcurve, &extrusion);
                }
                // The side's parameter is a spline's and not the angle, so the
                // edge and its p-curve on the cap change with it.
                let (curve, pcurve) = NurbsCurve::from_circle_on_plane(curve, frame, tolerance)?;
                let extrusion = extrude_spline(&curve, vector, length, tolerance)?;
                self.segment(curve, pcurve, &extrusion)
            }
            ProfileEdge::Spline { curve, pcurve } => {
                let extrusion = extrude_spline(curve, vector, length, tolerance)?;
                self.segment(curve.clone(), pcurve.clone(), &extrusion)
            }
        }
    }

    fn segment(
        &self,
        curve: impl Curve + Send + Sync + 'static,
        on_cap: impl Curve2 + Send + Sync + 'static,
        extrusion: &Extrusion,
    ) -> Result<Segment, ConstructError> {
        let Extrusion { surface, map, .. } = extrusion;
        let ParameterMap { shear, scale } = *map;
        let domain = curve.domain();
        let across = |s| straight(map.apply(0.0, s), Vector2::new(1.0, 0.0), domain);
        let up = |t| straight((t, 0.0), Vector2::new(shear, scale), self.rise);
        Ok(Segment {
            curves: self.motion.ends(curve)?,
            on_cap: Arc::new(on_cap),
            on_side: [across(0.0)?, across(self.rise.end())?],
            uprights: [up(domain.start())?, up(domain.end())?],
            // The surface's normal is the ring's direction crossed with the push
            // unless its `v` runs against the push, as on a cylinder pushed
            // against its axis.
            side: LayeredSurface::new(shared(surface), scale > 0.0),
            still: false,
        })
    }

    /// The upright from a corner of the profile.
    fn up(&self, foot: Point3) -> Result<Option<SharedCurve>, GeometryError> {
        let line = Line::new(foot, self.direction, self.rise, self.motion.tolerance)?;
        Ok(Some(Arc::new(line)))
    }

    fn finish(
        &self,
        mut geometry: LayeredGeometry,
        holes: &[Vec<Segment>],
        ids: IdSource,
    ) -> Result<LayeredBody, ExtrudeError> {
        for hole in holes {
            geometry = self
                .motion
                .with_hole(geometry, hole, |_, foot| self.up(foot))?;
        }
        let built = self.motion.build(geometry, ids)?;
        let checked = built.body().validate_geometry(self.motion.tolerance);
        checked.map_err(|error| ExtrudeError::Invalid { error })?;
        Ok(built)
    }
}

fn shared(surface: &ExtrudedSurface) -> Arc<dyn Surface + Send + Sync> {
    match surface {
        ExtrudedSurface::Plane(plane) => Arc::new(*plane),
        ExtrudedSurface::Cylinder(cylinder) => Arc::new(*cylinder),
        ExtrudedSurface::Spline(spline) => Arc::new(spline.clone()),
    }
}
