//! Swept bodies: a planar profile, with any holes, carried along a path.

use crate::layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredRing, LayeredSides, LayeredSurface,
    build_layered,
};
use crate::loft::layered_sides;
use crate::moved_profile::{SharedCurve2, straight};
use construct::{
    ConstructError, FrameError, FrameRule, LoftPiece, PathFrames, Profile, ProfileEdge,
    ProfileLoop, SweepLimits, sweep,
};
use geometry::{
    Curve, Frame, GeometryError, ParameterRange, Plane, Point3, RigidTransform, Vector2,
};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsError};
use std::fmt;
use std::sync::Arc;
use topology::{EdgeGeometry, GeometricError, IdSource};

/// Where the profile of a sweep is drawn.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepPlacement {
    /// In the model: the profile is where it is, at the start of the path, and
    /// keeps its place in the path's frames from there.
    #[default]
    InPlace,
    /// In the frame at the start of the path: the profile's origin is the
    /// frame's, on the path, its `x` and `y` are the frame's x and y axes and its
    /// `z` the path's tangent. A profile drawn in the plane `z = 0` lies square
    /// to the path.
    InFrame,
}

/// How a profile is swept along a path.
///
/// There is no `Default`: the tolerance in [`SweepLimits`] has none.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SweepBodyOptions {
    /// The rule for the frames that carry the profile.
    pub rule: FrameRule,
    /// How close the surfaces must be to the exact sweep.
    pub limits: SweepLimits,
    /// Where the profile is drawn.
    pub placement: SweepPlacement,
}

impl SweepBodyOptions {
    /// Frames by `rule`, surfaces within `limits`, and a profile
    /// [in place](SweepPlacement::InPlace).
    #[must_use]
    pub fn new(rule: FrameRule, limits: SweepLimits) -> Self {
        Self {
            rule,
            limits,
            placement: SweepPlacement::default(),
        }
    }

    /// Sets where the profile is drawn.
    #[must_use]
    pub fn with_placement(mut self, placement: SweepPlacement) -> Self {
        self.placement = placement;
        self
    }
}

/// Why a profile was not swept.
///
/// Matching on a variant with named fields needs `..`, so that fields can be
/// added.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SweepError {
    /// The path's ends are less than the linear tolerance apart, `distance`. A
    /// sweep round a closed path is not built.
    #[non_exhaustive]
    ClosedPath { distance: f64 },
    /// The profile is not square to the path at its start: a control point is
    /// `offset`, the linear tolerance or more, out of the plane through the
    /// profile's origin square to the tangent. A tilted profile is not built.
    #[non_exhaustive]
    NotSquare { offset: f64 },
    /// The path or the surfaces were refused: among others a path with a corner
    /// ([`FrameError::Crease`](construct::FrameError::Crease)), a profile that
    /// would fold over itself where the path curves tightly
    /// ([`ConstructError::SweepFolds`]) and a tolerance that was not met.
    Construct(ConstructError),
    /// Corner `corner` of the profile ends `distance`, less than the linear
    /// tolerance, from where it started. The corners are counted as in the
    /// report: corner `i` is where edge `i` starts.
    #[non_exhaustive]
    CornersMeet { corner: usize, distance: f64 },
    /// The faces could not be put together.
    Layered(LayeredError),
    /// The finished body failed [`Body::validate_geometry`]. The entity that the
    /// error names was in that body, which is gone.
    ///
    /// [`Body::validate_geometry`]: topology::Body::validate_geometry
    #[non_exhaustive]
    Invalid { error: GeometricError },
}

impl fmt::Display for SweepError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ClosedPath { distance } => write!(
                f,
                "the path's ends are only {distance} mm apart, and a closed path is not supported"
            ),
            Self::NotSquare { offset } => write!(
                f,
                "the profile is {offset} mm out of square to the path at its start"
            ),
            Self::Construct(error) => error.fmt(f),
            Self::CornersMeet { corner, distance } => write!(
                f,
                "corner {corner} ends only {distance} mm from where it started"
            ),
            Self::Layered(error) => error.fmt(f),
            Self::Invalid { error } => write!(f, "the swept body is not valid: {error}"),
        }
    }
}

impl std::error::Error for SweepError {}

impl From<ConstructError> for SweepError {
    fn from(error: ConstructError) -> Self {
        Self::Construct(error)
    }
}

impl From<GeometryError> for SweepError {
    fn from(error: GeometryError) -> Self {
        Self::Construct(error.into())
    }
}

impl From<NurbsError> for SweepError {
    fn from(error: NurbsError) -> Self {
        Self::Construct(error.into())
    }
}

impl From<LayeredError> for SweepError {
    fn from(error: LayeredError) -> Self {
        Self::Layered(error)
    }
}

/// Carries `profile` along `path` and gives the solid it sweeps, with IDs from
/// `ids` and its change report.
///
/// The profile is placed by [`SweepBodyOptions::placement`] and then keeps its
/// place in the path's frames, which follow [`SweepBodyOptions::rule`]. It must
/// be square to the path at the start: its plane may hold neither the tangent
/// nor lean to it. The path may pass through it or beside it, and the profile
/// may lie ahead of the start or behind it. The start cap is on the profile's
/// plane and the end cap on that plane carried to the end of the path, and every
/// face's normal, with its sense, points out of the solid. Each hole of the
/// profile is a tunnel from cap to cap.
///
/// Each edge of the profile sweeps one side, a
/// [`NurbsSurface`](nurbs::NurbsSurface) fitted by [`sweep`], also where the
/// path is straight or a circle. So its error is that function's: at most
/// [`SweepLimits::tolerance`] where it is measured, and not proved between. Its
/// fold test looks at the same places only, so a profile that passes the centre
/// of curvature by a little between them is not found. The edges are taken from
/// the stored surfaces, not from the exact sweep, so the error opens no gap. Each
/// loop of the profile is fitted on its own.
///
/// So the sides of a hole and the outside get sections of their own, and each may
/// be off by the sweep tolerance: a wall between them thinner than twice that can
/// come out crossed, and the body still passes every check. Keep the tolerance
/// well under the thinnest wall.
///
/// For now a smooth piece of the path that turns a long way can be refused with
/// [`SweepToleranceNotMet`](ConstructError::SweepToleranceNotMet), such as a
/// spiral of 3.5 turns in one piece. The same path with more knots is swept.
///
/// The report's roles are those of [`build_layered`](crate::build_layered), with
/// one layer. Their request index is the position in `profile.outer().edges()`,
/// also when the profile turned the caller's loop round. The edges of the holes
/// are counted on from there, hole by hole in the order of `profile.holes()`.
///
/// # Errors
///
/// In this order:
/// - [`SweepError::ClosedPath`] if the path's ends are less than the linear
///   tolerance apart (`<`);
/// - [`SweepError::Construct`] with what [`PathFrames::new`] refuses, such as a
///   path with a corner at one of its breaks;
/// - [`SweepError::Construct`] with
///   [`FrameError::Crease`](construct::FrameError::Crease) for a path that stops
///   and turns back between its breaks. Each smooth piece is looked at in 256
///   equal steps, and where the tangents at the ends of a span are more than a
///   right angle apart the span is halved until both halves are no longer than
///   the linear tolerance (`<=`);
/// - [`SweepError::Construct`] if the rule gives no frame at the start or the
///   end of the path;
/// - [`SweepError::NotSquare`] if a control point of the profile is the linear
///   tolerance or more out of square (`>=`);
/// - [`SweepError::Construct`] with what [`sweep`] refuses, for the outer loop
///   and then each hole: a profile that reaches the radius of curvature, where
///   it would fold over itself, a tolerance that is not met, sections that a
///   loft refuses, such as a spline whose end weights differ, and the rest;
/// - [`SweepError::CornersMeet`] if a corner ends less than the linear tolerance
///   from where it started (`<`);
/// - [`SweepError::Layered`] if the body has no IDs left;
/// - [`SweepError::Invalid`] if the body fails `validate_geometry` with
///   `tolerance`, as a solid does that a sweep tolerance much coarser than the
///   profile has left inside out.
///
/// A body that meets itself away from where the path bends is not found: a path
/// that comes back beside itself closer than the profile is wide, or a profile
/// that crosses itself.
pub fn sweep_solid(
    profile: &Profile,
    path: &dyn Curve,
    options: SweepBodyOptions,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, SweepError> {
    build(profile, path, options, true, tolerance, ids)
}

/// The sides of [`sweep_solid`] without its caps: a sheet that is open at both
/// ends, whose front is the outside of the solid. A profile with holes gives one
/// sheet body with an open shell for each loop: the outer one first, and then the
/// holes in their order.
///
/// Everything else is as for the solid, errors included, but a sheet has no
/// inside and is not refused for coming out inside out.
pub fn sweep_sheet(
    profile: &Profile,
    path: &dyn Curve,
    options: SweepBodyOptions,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, SweepError> {
    build(profile, path, options, false, tolerance, ids)
}

fn build(
    profile: &Profile,
    path: &dyn Curve,
    options: SweepBodyOptions,
    solid: bool,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, SweepError> {
    let domain = path.domain();
    let distance = (path.evaluate(domain.end())? - path.evaluate(domain.start())?).length();
    if tolerance.is_zero(distance) {
        return Err(SweepError::ClosedPath { distance });
    }
    let frames = PathFrames::new(path, options.rule, tolerance).map_err(ConstructError::Frame)?;
    check_turns(path, tolerance)?;
    let frame_at = |u| frames.frame_at(u).map_err(ConstructError::Frame);
    let (start, end) = (frame_at(domain.start())?, frame_at(domain.end())?);

    let to_start = match options.placement {
        SweepPlacement::InPlace => None,
        SweepPlacement::InFrame => Some(RigidTransform::new(start)),
    };
    let mut plane = *profile.frame();
    if let Some(to) = &to_start {
        plane = to.apply_frame(&plane)?;
    }
    let loops = std::iter::once(profile.outer()).chain(profile.holes());
    let loops = loops
        .map(|bound| segments(bound, to_start.as_ref()))
        .collect::<Result<Vec<_>, SweepError>>()?;
    check_square(&loops, &plane, &start, tolerance)?;

    let mut tubes = Vec::with_capacity(loops.len());
    for segments in &loops {
        let swept = sweep(segments, path, options.rule, options.limits, tolerance)?;
        let Some(piece) = swept.loft.pieces().first() else {
            return Err(ConstructError::NoSegments.into());
        };
        tubes.push(Tube::new(piece)?);
    }
    check_corners(&tubes, tolerance)?;

    let caps = match tubes.first() {
        Some(outer) if solid => {
            let back = RigidTransform::new(start).inverse()?;
            let motion = RigidTransform::new(end).compose(&back)?;
            let far = motion.apply_frame(&plane)?;
            Some([
                Cap::new(plane, &outer.rings[0], tolerance)?,
                Cap::new(far, &outer.rings[1], tolerance)?,
            ])
        }
        _ => None,
    };
    let mut built = build_layered(geometry(tubes, caps.as_ref(), tolerance)?, ids)?;
    // Against the profile's normal the rings go clockwise seen from the end, so
    // the body was built inside out.
    if plane.z_axis().dot(start.z_axis()) < 0.0 {
        built.invert()?;
    }
    let checked = built.body().validate_geometry(tolerance);
    checked.map_err(|error| SweepError::Invalid { error })?;
    Ok(built)
}

/// The edges of a loop as splines, put where the placement says.
fn segments(
    bound: &ProfileLoop,
    to_start: Option<&RigidTransform>,
) -> Result<Vec<NurbsCurve>, SweepError> {
    let edges = bound.edges().iter();
    edges
        .map(|edge| {
            let curve = match edge {
                ProfileEdge::Line { curve, .. } => NurbsCurve::from_line(curve)?,
                ProfileEdge::Circle { curve, .. } => NurbsCurve::from_circle(curve)?,
                ProfileEdge::Spline { curve, .. } => curve.clone(),
            };
            let Some(to) = to_start else {
                return Ok(curve);
            };
            let points = curve.control_points().iter();
            let points = points.map(|&point| to.apply_point(point));
            let points = points.collect::<Result<_, _>>()?;
            let weights = curve.weights().to_vec();
            Ok(NurbsCurve::new(curve.knots().clone(), points, weights)?)
        })
        .collect()
}

/// The equal steps of each smooth piece of a path in which [`check_turns`]
/// looks for a reversal.
const TURN_STEPS: u32 = 256;

/// Fails where the path stops and turns back between its breaks, where
/// [`PathFrames`] looks for no corner: the tangents at the two ends of a span
/// stay more than a right angle apart until both halves of the span are no
/// longer than the linear tolerance.
fn check_turns(path: &dyn Curve, tolerance: Tolerance) -> Result<(), SweepError> {
    let domain = path.domain();
    let mut ends = vec![domain.start()];
    ends.extend(path.breaks());
    ends.push(domain.end());
    for piece in ends.windows(2) {
        let step = (piece[1] - piece[0]) / f64::from(TURN_STEPS);
        let at = |k| (piece[0] + f64::from(k) * step).min(piece[1]);
        let mut spans: Vec<_> = (0..TURN_STEPS).rev().map(|k| (at(k), at(k + 1))).collect();
        while let Some((a, b)) = spans.pop() {
            let (from, to) = (path.tangent(a, tolerance)?, path.tangent(b, tolerance)?);
            if from.dot(to) >= 0.0 {
                continue;
            }
            let parameter = 0.5 * (a + b);
            let middle = path.evaluate(parameter)?;
            let short = (path.evaluate(a)? - middle).length() <= tolerance.linear()
                && (path.evaluate(b)? - middle).length() <= tolerance.linear();
            if short || parameter <= a || parameter >= b {
                let angle = from.cross(to).length().atan2(from.dot(to));
                let crease = FrameError::Crease { parameter, angle };
                return Err(ConstructError::Frame(crease).into());
            }
            spans.extend([(parameter, b), (a, parameter)]);
        }
    }
    Ok(())
}

/// Refuses a profile that is not in a plane square to the path at its start.
/// Only then does it fold exactly where [`sweep`] says it does.
fn check_square(
    loops: &[Vec<NurbsCurve>],
    plane: &Frame,
    start: &Frame,
    tolerance: Tolerance,
) -> Result<(), SweepError> {
    let points = loops.iter().flatten().flat_map(NurbsCurve::control_points);
    let along = start.z_axis();
    let offset = points
        .map(|&point| (point - plane.origin()).dot(along).abs())
        .fold(0.0, f64::max);
    if tolerance.is_zero(offset) {
        Ok(())
    } else {
        Err(SweepError::NotSquare { offset })
    }
}

/// The sides of one loop, and the edges of the stored surfaces at both ends.
struct Tube {
    sides: LayeredSides,
    /// At the start and at the end.
    rings: [Vec<NurbsCurve>; 2],
}

impl Tube {
    fn new(piece: &LoftPiece) -> Result<Self, ConstructError> {
        let mut rings = [Vec::new(), Vec::new()];
        for side in &piece.surfaces {
            let v = side.v_domain();
            rings[0].push(side.curve_at_v(v.start())?);
            rings[1].push(side.curve_at_v(v.end())?);
        }
        Ok(Self {
            sides: layered_sides(piece)?,
            rings,
        })
    }
}

/// Where a ring's edge starts.
fn start_of(curve: &NurbsCurve) -> Point3 {
    curve.control_points()[0]
}

fn check_corners(tubes: &[Tube], tolerance: Tolerance) -> Result<(), SweepError> {
    let feet = tubes.iter().flat_map(|tube| &tube.rings[0]);
    let heads = tubes.iter().flat_map(|tube| &tube.rings[1]);
    for (corner, (foot, head)) in feet.zip(heads).enumerate() {
        let distance = (start_of(head) - start_of(foot)).length();
        if tolerance.is_zero(distance) {
            return Err(SweepError::CornersMeet { corner, distance });
        }
    }
    Ok(())
}

/// The flat face at one end of a solid: the plane of `frame`, wide enough for
/// the outer ring.
struct Cap {
    frame: Frame,
    surface: Arc<Plane>,
}

impl Cap {
    fn new(frame: Frame, outer: &[NurbsCurve], tolerance: Tolerance) -> Result<Self, SweepError> {
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for curve in outer {
            let pcurve = curve.pcurve_on_plane(&frame, tolerance)?;
            for point in pcurve.control_points() {
                for (k, x) in [point.u, point.v].into_iter().enumerate() {
                    low[k] = low[k].min(x);
                    high[k] = high[k].max(x);
                }
            }
        }
        // Wider than the ring, so that rounding puts no p-curve outside.
        let widen = tolerance.linear();
        let side = |k: usize| ParameterRange::new(low[k] - widen, high[k] + widen);
        let surface = Arc::new(Plane::new(frame, side(0)?, side(1)?, tolerance)?);
        Ok(Self { frame, surface })
    }
}

/// A ring at `v` on its side, or on a cap. The `along` p-curve of the ring at
/// the start is on the side and `against` on the cap; at the end it is the other
/// way round. A sheet has no cap, and what is given for one is not read.
fn ring(
    curves: &[NurbsCurve],
    cap: Option<&Cap>,
    at_end: bool,
    tolerance: Tolerance,
) -> Result<LayeredRing, SweepError> {
    let mut edges = Vec::with_capacity(curves.len());
    for curve in curves {
        let on_side = |v| straight((0.0, v), Vector2::new(1.0, 0.0), curve.domain());
        let side = on_side(if at_end { 1.0 } else { 0.0 })?;
        let flat: SharedCurve2 = match cap {
            Some(cap) => Arc::new(curve.pcurve_on_plane(&cap.frame, tolerance)?),
            None => side.clone(),
        };
        let (along, against) = if at_end { (flat, side) } else { (side, flat) };
        edges.push(EdgeGeometry {
            curve: Arc::new(curve.clone()),
            along,
            against,
        });
    }
    let points = curves.iter().map(start_of).collect();
    Ok(LayeredRing::new(points, edges))
}

/// The stack of each loop: the outer one, and each hole inside it.
fn geometry(
    tubes: Vec<Tube>,
    caps: Option<&[Cap; 2]>,
    tolerance: Tolerance,
) -> Result<LayeredGeometry, SweepError> {
    let start_cap = caps.map(|[cap, _]| cap);
    let end_cap = caps.map(|[_, cap]| cap);
    let mut tubes = tubes.into_iter().map(|tube| {
        let start = ring(&tube.rings[0], start_cap, false, tolerance)?;
        let end = ring(&tube.rings[1], end_cap, true, tolerance)?;
        Ok::<_, SweepError>((start, tube.sides, end))
    });
    let Some((start, sides, end)) = tubes.next().transpose()? else {
        return Err(ConstructError::NoSegments.into());
    };
    let mut geometry = match caps {
        // The normals are those of a profile that sets off along its own: into
        // the solid at the start and out of it at the end.
        Some([from, to]) => LayeredGeometry::solid(
            start,
            LayeredSurface::new(from.surface.clone(), false),
            sides,
            end,
            LayeredSurface::new(to.surface.clone(), true),
        ),
        None => LayeredGeometry::sheet(start, sides, end),
    };
    for hole in tubes {
        let (start, sides, end) = hole?;
        geometry = geometry.with_hole(start, vec![(sides, end)]);
    }
    Ok(geometry)
}
