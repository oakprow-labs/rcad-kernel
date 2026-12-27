//! What extruded and revolved bodies share: a profile that moves from the start
//! of a stack to its end, with a side for each of its edges.

use crate::layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredRing, LayeredSides, LayeredSurface,
    build_layered,
};
use construct::{Profile, ProfileEdge};
use geometry::{
    Curve, Curve2, GeometryError, Line2, ParameterRange, Plane, Point2, Point3, RigidTransform,
    Surface, Vector2,
};
use numeric::Tolerance;
use std::sync::Arc;
use topology::{EdgeGeometry, IdSource};

pub(crate) type SharedCurve = Arc<dyn Curve + Send + Sync>;
pub(crate) type SharedCurve2 = Arc<dyn Curve2 + Send + Sync>;

/// How the profile gets from the start of the stack to the end.
pub(crate) struct Motion {
    pub transform: RigidTransform,
    /// Whether it sets off against the profile's normal.
    pub against_normal: bool,
    pub tolerance: Tolerance,
}

/// One edge of the profile and the side that it sweeps.
pub(crate) struct Segment {
    /// At the start and at the end.
    pub curves: [SharedCurve; 2],
    /// The p-curve of both on their caps.
    pub on_cap: SharedCurve2,
    /// The p-curve of each on the side.
    pub on_side: [SharedCurve2; 2],
    /// The p-curves on the side of the uprights at the edge's start and end.
    pub uprights: [SharedCurve2; 2],
    /// The side. The sense is for a stack whose rings go anticlockwise seen from
    /// the end, where the direction of a ring crossed with the motion is out.
    pub side: LayeredSurface,
    /// Whether the edge stays where it is, as one on the axis of a turn does. It
    /// then has no side: what stands in for one, and for what is round it, is on
    /// the end cap, and [`share_still_edges`] takes it out again.
    ///
    /// [`share_still_edges`]: crate::on_axis::share_still_edges
    pub still: bool,
}

impl Segment {
    /// The edge at the end of the stack.
    pub fn far(&self) -> EdgeGeometry {
        EdgeGeometry {
            curve: self.curves[1].clone(),
            along: self.on_cap.clone(),
            against: self.on_side[1].clone(),
        }
    }

    /// The edge as the seam of its side, which goes all the way round.
    pub fn seam(&self) -> EdgeGeometry {
        EdgeGeometry {
            curve: self.curves[0].clone(),
            along: self.on_side[1].clone(),
            against: self.on_side[0].clone(),
        }
    }
}

impl Motion {
    /// An edge at the start and at the end.
    pub fn ends(
        &self,
        curve: impl Curve + Send + Sync + 'static,
    ) -> Result<[SharedCurve; 2], GeometryError> {
        let far = curve.moved(&self.transform)?;
        Ok([Arc::new(curve), far])
    }

    /// The solid between `caps`, the profile's plane and where it ends up, one
    /// layer high. `upright` gives the path of a corner of the profile, from its
    /// position in the loop and where it is, or `None` if it stays where it is.
    pub fn solid(
        &self,
        [start, end]: [LayeredSurface; 2],
        segments: &[Segment],
        upright: impl Fn(usize, Point3) -> Result<Option<SharedCurve>, GeometryError>,
    ) -> Result<LayeredGeometry, GeometryError> {
        let (feet, sides, heads) = self.rings_and_sides(segments, upright)?;
        Ok(LayeredGeometry::solid(feet, start, sides, heads, end))
    }

    /// The sides of [`solid`](Self::solid) without its caps.
    pub fn sheet(
        &self,
        segments: &[Segment],
        upright: impl Fn(usize, Point3) -> Result<Option<SharedCurve>, GeometryError>,
    ) -> Result<LayeredGeometry, GeometryError> {
        let (feet, sides, heads) = self.rings_and_sides(segments, upright)?;
        Ok(LayeredGeometry::sheet(feet, sides, heads))
    }

    /// Adds what a hole of the profile sweeps to [`solid`](Self::solid) or
    /// [`sheet`](Self::sheet).
    pub fn with_hole(
        &self,
        geometry: LayeredGeometry,
        segments: &[Segment],
        upright: impl Fn(usize, Point3) -> Result<Option<SharedCurve>, GeometryError>,
    ) -> Result<LayeredGeometry, GeometryError> {
        let (feet, sides, heads) = self.rings_and_sides(segments, upright)?;
        Ok(geometry.with_hole(feet, vec![(sides, heads)]))
    }

    /// The caps, on the profile's plane and where the motion takes it. The outer
    /// rings go anticlockwise about its normal, so the normal points into the
    /// stack at the start and out of it at the end.
    pub fn caps(&self, profile: &Profile) -> Result<[LayeredSurface; 2], GeometryError> {
        let plane = cap(profile, self.tolerance)?;
        let end = plane.moved(&self.transform)?;
        Ok([
            LayeredSurface::new(Arc::new(plane), false),
            LayeredSurface::new(end, true),
        ])
    }

    fn rings_and_sides(
        &self,
        segments: &[Segment],
        upright: impl Fn(usize, Point3) -> Result<Option<SharedCurve>, GeometryError>,
    ) -> Result<(LayeredRing, LayeredSides, LayeredRing), GeometryError> {
        let (mut feet, mut near_edges) = (Vec::new(), Vec::new());
        let (mut heads, mut far_edges) = (Vec::new(), Vec::new());
        let (mut uprights, mut sides) = (Vec::new(), Vec::new());
        let before = segments.last().into_iter().chain(segments);
        for (corner, (before, segment)) in before.zip(segments).enumerate() {
            let near = &segment.curves[0];
            let foot = near.evaluate(near.domain().start())?;
            feet.push(foot);
            heads.push(self.transform.apply_point(foot)?);
            near_edges.push(EdgeGeometry {
                curve: near.clone(),
                along: segment.on_side[0].clone(),
                against: segment.on_cap.clone(),
            });
            far_edges.push(segment.far());
            uprights.push(EdgeGeometry {
                // For a corner that stays where it is any curve will do.
                curve: upright(corner, foot)?.unwrap_or_else(|| near.clone()),
                along: before.uprights[1].clone(),
                against: segment.uprights[0].clone(),
            });
            sides.push(segment.side.clone());
        }
        Ok((
            LayeredRing::new(feet, near_edges),
            LayeredSides::new(uprights, sides),
            LayeredRing::new(heads, far_edges),
        ))
    }

    /// Builds the body and turns it the right way out.
    pub fn build(
        &self,
        geometry: LayeredGeometry,
        ids: IdSource,
    ) -> Result<LayeredBody, LayeredError> {
        let mut built = build_layered(geometry, ids)?;
        // Seen from the end, the rings then go clockwise, so the stack was built
        // inside out.
        if self.against_normal {
            built.invert()?;
        }
        Ok(built)
    }
}

pub(crate) fn straight(
    (u, v): (f64, f64),
    velocity: Vector2,
    domain: ParameterRange,
) -> Result<SharedCurve2, GeometryError> {
    Ok(Arc::new(Line2::new(Point2::new(u, v), velocity, domain)?))
}

/// The profile's plane, as large as the box round the outer loop's line ends, its
/// arcs' whole circles and its splines' control points, and wider by twice the
/// linear tolerance, so that no p-curve is outside: a turn draws an edge on to its
/// axis from less than that tolerance away, and the rest is for rounding. The holes
/// are inside the outer loop.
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
    let widen = 2.0 * tolerance.linear();
    let side = |k: usize| ParameterRange::new(low[k] - widen, high[k] + widen);
    Plane::new(*profile.frame(), side(0)?, side(1)?, tolerance)
}
