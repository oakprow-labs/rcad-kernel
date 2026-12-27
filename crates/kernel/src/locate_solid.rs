//! Where a point is with respect to a solid: on one of its faces, or on which
//! side of them, by following a ray from the point and counting the faces it
//! crosses.
//!
//! A ray gives an answer only if nothing about it is in doubt. If it is, the
//! next of a fixed list is tried.

use crate::face_pairs::{Extent, FacePairError, extent_on_any_surface, faces_by_id};
use crate::locate::{boundary_of, ends_of, widened};
use crate::{EntityRef, LocateError, PointInFace, locate_in_face};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane, Point3,
    Surface, Vector3,
};
use intersect::{Contact, CurveSurfaceIntersection, intersect_curve_surface};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use topology::{Body, BodyKind, Edge, Face, Handle, TopologyError, Vertex};

/// Where a point is with respect to a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PointInSolid {
    /// Enclosed by the solid's faces, and on none of them.
    Inside,
    /// Not enclosed by them, and on none: in a void, too.
    Outside,
    /// On a face, clear of every edge and vertex.
    OnFace(Handle<Face>),
    /// Within the tolerance of an edge, and of no vertex.
    OnEdge(Handle<Edge>),
    /// Within the tolerance of a vertex.
    OnVertex(Handle<Vertex>),
}

/// Why a point could not be placed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum PointInSolidError {
    /// The body is a sheet, which has no inside.
    NotASolid,
    /// The face is on a surface other than a plane or a cylinder, and a ray
    /// that might have given an answer comes near it.
    UnsupportedSurface(EntityRef),
    /// Every ray of the list was in doubt.
    BudgetExceeded,
    /// A face or an edge could not be measured from a point.
    Locate(LocateError),
}

impl From<LocateError> for PointInSolidError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<TopologyError> for PointInSolidError {
    fn from(e: TopologyError) -> Self {
        Self::Locate(e.into())
    }
}

impl From<GeometryError> for PointInSolidError {
    fn from(e: GeometryError) -> Self {
        Self::Locate(e.into())
    }
}

impl From<FacePairError> for PointInSolidError {
    fn from(e: FacePairError) -> Self {
        match e {
            FacePairError::UnsupportedSurface(face) => Self::UnsupportedSurface(face),
            FacePairError::Topology(e) => e.into(),
            FacePairError::Geometry(e) => e.into(),
        }
    }
}

/// The directions of the rays, in the order they are tried.
///
/// The edges and planes of a model mostly run along its axes or at simple
/// slopes to them. A ray that does so too can lie in a plane, or run from the
/// middle of a box through its corner. So every direction here is over 4 degrees
/// from each one with whole coordinates up to 3, and from each plane square to an
/// axis or to a diagonal of two axes. No two are opposite, or become the same
/// when axes are swapped or turned round, so a symmetrical body does not block
/// them together.
///
/// There are 24, at least 35 degrees apart. At least 9 are in any half of the
/// sphere, which is what is left to a point just off an edge or a wall. That is
/// more than enough: an edge 10 mm long and 10 mm away blocks about one direction
/// in 7 million at a tolerance of 1e-5 mm, and one 10 tolerances away about one
/// in 30.
///
/// They were found by a random search for the largest least angle between two,
/// and are written as whole numbers so that every platform has the same.
const DIRECTIONS: [[f64; 3]; 24] = [
    [-31.0, 22.0, -77.0],
    [23.0, -7.0, 85.0],
    [-31.0, -82.0, -10.0],
    [96.0, 7.0, -23.0],
    [9.0, 95.0, 25.0],
    [6.0, -15.0, -84.0],
    [-66.0, 17.0, 57.0],
    [35.0, -88.0, 19.0],
    [-93.0, -15.0, -27.0],
    [61.0, 78.0, -13.0],
    [54.0, -43.0, -68.0],
    [-39.0, 67.0, 51.0],
    [-18.0, -55.0, 75.0],
    [66.0, -32.0, 50.0],
    [10.0, 73.0, -48.0],
    [-36.0, -45.0, -68.0],
    [-88.0, 36.0, 8.0],
    [20.0, 57.0, 78.0],
    [75.0, -48.0, -7.0],
    [47.0, 35.0, -80.0],
    [-75.0, -50.0, 32.0],
    [-42.0, 76.0, -7.0],
    [80.0, 33.0, 43.0],
    [8.0, -79.0, -53.0],
];

/// Where `point` is with respect to `body`, which must be a solid that passes
/// [`check_operands`](crate::check_operands) at `tolerance`.
///
/// Until voids are modelled (V1), that check refuses a solid with a void, and
/// it always refuses one that is inside out. What is said below of both is what
/// this function does with them all the same.
///
/// Whether it is on a face is decided first, by [`locate_in_face`]: strictly
/// closer than the tolerance, or than that stored on an edge or a vertex. A
/// vertex is named before an edge and an edge before a face; of two of a kind,
/// the one found on the face with the lower ID.
///
/// Otherwise it is inside if a ray from it crosses the faces an odd number of
/// times. So a point in a void is outside, one in a piece within that void is
/// inside, and several shells need no order. Which way the faces point does not
/// matter either: a solid turned [inside out](Body::invert) has the same inside,
/// the part of space that its faces enclose. A point that is clear of the box
/// around the solid is outside without a ray, however far away it is.
///
/// # Errors
///
/// [`PointInSolidError::BudgetExceeded`] if all 24 rays are in doubt (see
/// `Solid::cast`), and [`PointInSolidError::UnsupportedSurface`] instead if one
/// of them was stopped by a face that is on neither a plane nor a cylinder. Such
/// a face is no obstacle to a ray that misses its box, nor to a point that is
/// on a face.
// Only tests ask about one point alone; a boolean keeps the `Solid`.
#[cfg_attr(not(test), expect(dead_code))]
pub(crate) fn locate_in_solid(
    body: &Body,
    point: Point3,
    tolerance: Tolerance,
) -> Result<PointInSolid, PointInSolidError> {
    if !point.is_finite() {
        return Err(LocateError::NonFinitePoint.into());
    }
    match Solid::new(body, tolerance)? {
        Some(solid) => solid.locate(point),
        None => Ok(PointInSolid::Outside),
    }
}

/// How far a ray goes on past the box of the solid, in tolerances, on top of the
/// size of the box.
const CLEARANCE: f64 = 8192.0;

/// A solid with the box of each of its faces, to place many points against it.
pub(crate) struct Solid<'a> {
    pub(crate) body: &'a Body,
    tolerance: Tolerance,
    /// In the order of their IDs, so that the answer does not depend on how the
    /// body is stored.
    faces: Vec<(Handle<Face>, Extent)>,
    around: Extent,
}

/// The faces that a ray crosses, each with whether it goes out there.
#[cfg(test)]
pub(crate) type Seen = Vec<(Handle<Face>, bool)>;

/// A place where a ray crosses a face.
struct Crossing {
    parameter: f64,
    /// Whether the ray goes the way the face points.
    outwards: bool,
}

impl<'a> Solid<'a> {
    /// `None` for a body with no faces, which has no inside.
    pub(crate) fn new(
        body: &'a Body,
        tolerance: Tolerance,
    ) -> Result<Option<Self>, PointInSolidError> {
        if body.kind() != BodyKind::Solid {
            return Err(PointInSolidError::NotASolid);
        }
        let faces = faces_by_id(body)
            .into_iter()
            .map(|face| Ok((face, extent_on_any_surface(body, face, tolerance)?)))
            .collect::<Result<Vec<_>, FacePairError>>()?;
        let extents = faces.iter().map(|&(_, extent)| extent);
        Ok(extents.reduce(Extent::union).map(|around| Self {
            body,
            tolerance,
            faces,
            around,
        }))
    }

    /// Where a finite `point` is, as [`locate_in_solid`] has it.
    pub(crate) fn locate(&self, point: Point3) -> Result<PointInSolid, PointInSolidError> {
        let here = Extent::of_point(point, self.tolerance)?;
        if !self.around.can_meet(&here) {
            return Ok(PointInSolid::Outside);
        }
        if let Some(on) = self.boundary_at(point, here)? {
            return Ok(on);
        }
        let mut refused = PointInSolidError::BudgetExceeded;
        for [x, y, z] in DIRECTIONS {
            match self.cast(point, Vector3::new(x, y, z)) {
                Ok(Some(side)) => return Ok(side),
                Ok(None) => {}
                Err(PointInSolidError::UnsupportedSurface(face)) => {
                    if refused == PointInSolidError::BudgetExceeded {
                        refused = PointInSolidError::UnsupportedSurface(face);
                    }
                }
                Err(e) => return Err(e),
            }
        }
        Err(refused)
    }

    fn named(&self, face: Handle<Face>) -> Result<EntityRef, TopologyError> {
        Ok(EntityRef::face(self.body.faces().id(face)?))
    }

    /// The vertex, edge or face that `point` is on.
    fn boundary_at(
        &self,
        point: Point3,
        here: Extent,
    ) -> Result<Option<PointInSolid>, PointInSolidError> {
        let mut found = None;
        for &(face, extent) in &self.faces {
            // An edge can be the tolerance from the surface, a vertex as far
            // again from the edge, and the point as far again from the vertex.
            let surface = self.body.faces().get(face)?.surface();
            let gap = distance_from_carrier(surface, point);
            if !extent.can_meet(&here) || gap.is_some_and(|gap| gap > 4.0 * extent.tolerance) {
                continue;
            }
            match locate_in_face(self.body, face, point, self.tolerance) {
                Ok(PointInFace::OnVertex(vertex)) => {
                    return Ok(Some(PointInSolid::OnVertex(vertex)));
                }
                Ok(PointInFace::OnEdge(edge)) => {
                    if !matches!(found, Some(PointInSolid::OnEdge(_))) {
                        found = Some(PointInSolid::OnEdge(edge));
                    }
                }
                Ok(PointInFace::Inside) => {
                    found = found.or(Some(PointInSolid::OnFace(face)));
                }
                Ok(PointInFace::Outside) => {}
                Err(LocateError::UnsupportedSurface) => {
                    return Err(PointInSolidError::UnsupportedSurface(self.named(face)?));
                }
                Err(e) => return Err(e.into()),
            }
        }
        Ok(found)
    }

    /// Whether the faces enclose `start`, which is on none of them, by the ray
    /// along `direction`; `None` if the ray is in doubt.
    ///
    /// # Why a ray that is not in doubt is right
    ///
    /// Take each face to be bounded by its edges' curves. The faces meet only to
    /// within the tolerance of an edge or a vertex. Fill the gaps there, and they
    /// are a closed surface, which a ray crosses an odd number of times from
    /// inside and an even number from outside. A ray that keeps the tolerance
    /// from every edge and vertex misses the filling. What is left is to count
    /// its crossings of the faces themselves.
    ///
    /// [`locate_in_face`] places a crossing against the p-curves instead. A
    /// p-curve is within the edge's tolerance of the curve, as far as
    /// [`Body::validate_geometry`] samples it, so it passes a point further than
    /// that from the curve on the same side. At a corner there is also the step
    /// from one p-curve to the next, which can leave the vertex by more than the
    /// tolerance. A ray that comes as near the vertex as the ends of that step
    /// are is in doubt too.
    ///
    /// The ray is in doubt if
    ///
    /// - it comes within the tolerance of an edge or a vertex of a face whose
    ///   box it reaches ([`passes_near`]), or that near a vertex as the p-curves
    ///   end from it;
    /// - it touches the whole plane or cylinder of such a face, or lies in it:
    ///   whether two crossings a tolerance deep are there or not is rounding;
    /// - it crosses one at too small an angle to say where, as below;
    /// - a crossing cannot be placed in the face, or is on an edge of it;
    /// - two crossings in a row go the same way through the boundary. That
    ///   cannot be, whichever way the faces point, so one was missed or the
    ///   solid is not sound.
    ///
    /// # How far the ray goes, and the angle
    ///
    /// Any length past the box finds the same crossings. But a line whose end is
    /// within the tolerance of a surface has a point there instead of the
    /// crossing nearby. So the line that is intersected runs both ways, to twice
    /// `clear`, which is past the box and `start`, and only what is ahead of
    /// `start` is counted. At a slope of `s` to the surface, that end stands for
    /// the crossings on `4 tolerance / s` of the line at most (half of that for a
    /// plane). As `s` is at least `8 tolerance / clear`, none of them is in the
    /// box.
    ///
    /// The rounding of a coordinate moves a crossing by that over `s`. With a
    /// height off by at most 8 ulps of the largest coordinate, `s` is at least 64
    /// ulps over the tolerance, so that a crossing is off by no more than an
    /// eighth of the tolerance. For a body so far from the origin that rounding
    /// comes near the tolerance, every ray is then in doubt.
    fn cast(
        &self,
        start: Point3,
        direction: Vector3,
    ) -> Result<Option<PointInSolid>, PointInSolidError> {
        let here = Extent::of_point(start, self.tolerance)?;
        let bounds = self.around.union(here).bounds;
        let clear = (bounds.max() - bounds.min()).length() + CLEARANCE * self.tolerance.linear();
        let both_ways = ParameterRange::new(-2.0 * clear, 2.0 * clear)?;
        let line = Line::new(start, direction, both_ways, self.tolerance)?;
        let mut crossings = Vec::new();
        for &(face, extent) in &self.faces {
            if !extent.is_reached_by(start, line.direction()) {
                continue;
            }
            match self.crossings(face, &line, clear)? {
                Some(found) => crossings.extend(found),
                None => return Ok(None),
            }
        }
        crossings.sort_by(|a, b| a.parameter.total_cmp(&b.parameter));
        if crossings
            .windows(2)
            .any(|two| two[0].outwards == two[1].outwards)
        {
            return Ok(None);
        }
        Ok(Some(if crossings.len() % 2 == 1 {
            PointInSolid::Inside
        } else {
            PointInSolid::Outside
        }))
    }

    /// The faces that a ray from `start` crosses, in order, each with whether it
    /// goes out there, or `None` if the ray is in doubt.
    #[cfg(test)]
    pub(crate) fn seen_from(
        &self,
        start: Point3,
        direction: Vector3,
    ) -> Result<Option<Seen>, PointInSolidError> {
        let bounds = self.around.union(Extent::of_point(start, self.tolerance)?);
        let clear = (bounds.bounds.max() - bounds.bounds.min()).length()
            + CLEARANCE * self.tolerance.linear();
        let both_ways = ParameterRange::new(-2.0 * clear, 2.0 * clear)?;
        let line = Line::new(start, direction, both_ways, self.tolerance)?;
        let mut seen = Vec::new();
        for &(face, extent) in &self.faces {
            if !extent.is_reached_by(start, line.direction()) {
                continue;
            }
            let Some(found) = self.crossings(face, &line, clear)? else {
                return Ok(None);
            };
            seen.extend(found.into_iter().map(|crossing| (face, crossing)));
        }
        seen.sort_by(|a, b| a.1.parameter.total_cmp(&b.1.parameter));
        let seen = seen.into_iter();
        Ok(Some(seen.map(|(face, at)| (face, at.outwards)).collect()))
    }

    /// Where the line crosses the face ahead of its origin, or `None` if that is
    /// in doubt.
    fn crossings(
        &self,
        face: Handle<Face>,
        line: &Line,
        clear: f64,
    ) -> Result<Option<Vec<Crossing>>, PointInSolidError> {
        let entity = self.body.faces().get(face)?;
        let Some(carrier) = Carrier::of(entity.surface(), line, self.tolerance)? else {
            return Err(PointInSolidError::UnsupportedSurface(self.named(face)?));
        };
        let shallow = self.least_slope(clear, carrier.away);
        if shallow > 1.0 || self.passes_near_boundary(face, line)? {
            return Ok(None);
        }
        let hits = match intersect_curve_surface(line, carrier.surface.as_ref(), self.tolerance) {
            Ok(CurveSurfaceIntersection::Empty) => return Ok(Some(Vec::new())),
            Ok(CurveSurfaceIntersection::Points(hits)) => hits,
            _ => return Ok(None),
        };
        let mut crossings = Vec::new();
        for hit in hits {
            let normal = carrier.surface.normal(hit.uv.u, hit.uv.v)?;
            let slope = normal.dot(line.direction());
            // The slope drops a touch by itself; the contact is a second guard.
            if hit.contact != Contact::Transversal || slope.abs() < shallow {
                return Ok(None);
            }
            if hit.parameter <= 0.0 {
                continue;
            }
            match locate_in_face(self.body, face, hit.point, self.tolerance) {
                Ok(PointInFace::Inside) => crossings.push(Crossing {
                    parameter: hit.parameter,
                    outwards: (slope > 0.0) == entity.same_sense(),
                }),
                Ok(PointInFace::Outside) => {}
                Err(LocateError::Topology(e)) => return Err(e.into()),
                _ => return Ok(None),
            }
        }
        Ok(Some(crossings))
    }

    /// The least slope to a surface at which a crossing is not in doubt, for a
    /// surface whose frame is `away` from the start of the ray: see
    /// [`cast`](Self::cast).
    fn least_slope(&self, clear: f64, away: f64) -> f64 {
        let linear = self.tolerance.linear();
        let (low, high) = (self.around.bounds.min(), self.around.bounds.max());
        let largest = [low.x, low.y, low.z, high.x, high.y, high.z]
            .into_iter()
            .fold(away, |largest, c| largest.max(c.abs()));
        (8.0 * linear / clear).max(64.0 * f64::EPSILON * largest / linear)
    }

    /// Whether the line, from its origin on, comes strictly closer to an edge or
    /// a vertex of the face than the tolerance, widened to the entity's own, or
    /// as near a vertex as a p-curve of the face ends from it, if that is more.
    fn passes_near_boundary(&self, face: Handle<Face>, line: &Line) -> Result<bool, LocateError> {
        let onwards = ParameterRange::new(0.0, line.domain().end())?;
        let ray = Line::new(line.origin(), line.direction(), onwards, self.tolerance)?;
        let boundary = boundary_of(self.body, face)?;
        let surface = self.body.faces().get(face)?.surface();
        let mut corners: Vec<_> = boundary.lone.into_iter().map(|v| (v, None)).collect();
        for handle in boundary.halfedges {
            let halfedge = self.body.halfedges().get(handle)?;
            let next = self.body.halfedges().get(halfedge.next())?;
            let (start, end) = ends_of(self.body, handle)?;
            corners.push((halfedge.origin(), Some(start)));
            corners.push((next.origin(), Some(end)));
            let edge = self.body.edges().get(halfedge.edge())?;
            let reach = widened(self.tolerance, edge.tolerance())?;
            if passes_near(&ray, edge.curve(), reach.linear())? {
                return Ok(true);
            }
        }
        for (corner, end) in corners {
            let corner = self.body.vertices().get(corner)?;
            let reach = widened(self.tolerance, corner.tolerance())?.linear();
            let gap = ray.nearest_point(corner.position())?.distance;
            if gap < reach && ahead(&ray, corner.position()) > 0.0 {
                return Ok(true);
            }
            // Behind the start too: what the step cuts off may be where it is.
            if let Some(end) = end {
                let off = (surface.evaluate(end.u, end.v)? - corner.position()).length();
                if off >= reach && gap <= off {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// How far `point` is from the whole plane or cylinder that `surface` is a part
/// of; `None` for another surface.
fn distance_from_carrier(surface: &dyn Surface, point: Point3) -> Option<f64> {
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        let frame = plane.frame();
        return Some((point - frame.origin()).dot(frame.z_axis()).abs());
    }
    let cylinder = any.downcast_ref::<Cylinder>()?;
    let frame = cylinder.frame();
    let from_axis = frame.z_axis().cross(point - frame.origin()).length();
    Some((from_axis - cylinder.radius()).abs())
}

/// The whole plane or cylinder that a face is on, as far as a line goes.
///
/// A point where a line touches a surface is not reported if it is off the
/// surface's patch, even if the line crosses the patch beside it. A patch that
/// the line cannot leave hides none.
struct Carrier {
    surface: Box<dyn Surface>,
    /// How far its frame is from the line's origin.
    away: f64,
}

impl Carrier {
    /// `None` for a surface that is neither.
    fn of(
        surface: &dyn Surface,
        line: &Line,
        tolerance: Tolerance,
    ) -> Result<Option<Self>, GeometryError> {
        let reach = |frame: &Frame| {
            let away = (line.origin() - frame.origin()).length();
            let far = away + 2.0 * line.domain().end();
            ParameterRange::new(-far, far).map(|side| (away, side))
        };
        let any = surface.as_any();
        if let Some(plane) = any.downcast_ref::<Plane>() {
            let (away, side) = reach(plane.frame())?;
            let whole = Plane::new(*plane.frame(), side, side, tolerance)?;
            let surface = Box::new(whole);
            return Ok(Some(Self { surface, away }));
        }
        let Some(cylinder) = any.downcast_ref::<Cylinder>() else {
            return Ok(None);
        };
        let (away, side) = reach(cylinder.frame())?;
        let turn = ParameterRange::FULL_TURN;
        let whole = Cylinder::new(*cylinder.frame(), cylinder.radius(), turn, side, tolerance)?;
        let surface = Box::new(whole);
        Ok(Some(Self { surface, away }))
    }
}

/// How far along the ray `point` is. If that is not positive, no place on the ray
/// is nearer to it than the start.
fn ahead(ray: &Line, point: Point3) -> f64 {
    (point - ray.origin()).dot(ray.direction())
}

/// How many pieces of an edge are measured against one ray at most.
const STEPS: usize = 4096;

/// Whether `ray` comes strictly closer to `curve` than `reach`, or so near to
/// that that [`STEPS`] pieces do not settle it. The start of the ray must not be
/// closer to the curve than `reach`.
///
/// A piece of the curve is no further from its middle than the speed times half
/// its length in the parameter. It is clear of the ray if the middle is further
/// than that from being too close, or from being ahead of the ray's start; if
/// neither, it is halved.
fn passes_near(ray: &Line, curve: &dyn Curve, reach: f64) -> Result<bool, LocateError> {
    let Some(speed) = speed(curve)? else {
        return Ok(true);
    };
    let domain = curve.domain();
    let mut pieces = vec![(domain.start(), domain.end())];
    for _ in 0..STEPS {
        let Some((from, to)) = pieces.pop() else {
            return Ok(false);
        };
        let middle = 0.5 * (from + to);
        let spread = 0.5 * (to - from) * speed;
        let point = curve.evaluate(middle)?;
        let gap = ray.nearest_point(point)?.distance;
        let ahead = ahead(ray, point);
        if gap - spread >= reach || ahead + spread <= 0.0 {
            continue;
        }
        if gap < reach && ahead > 0.0 {
            return Ok(true);
        }
        pieces.push((from, middle));
        pieces.push((middle, to));
    }
    Ok(!pieces.is_empty())
}

/// The most that a unit of the curve's parameter moves a point on it, in
/// millimetres, or more; `None` if that has no bound in an `f64`.
fn speed(curve: &dyn Curve) -> Result<Option<f64>, LocateError> {
    let any = curve.as_any();
    if any.is::<Line>() {
        Ok(Some(1.0))
    } else if let Some(circle) = any.downcast_ref::<Circle>() {
        Ok(Some(circle.radius()))
    } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
        Ok(Some(ellipse.x_radius().max(ellipse.y_radius())))
    } else if let Some(spline) = any.downcast_ref::<NurbsCurve>() {
        Ok(spline.derivative_bounds().ok().map(|bounds| bounds[1]))
    } else {
        Err(LocateError::UnsupportedCurve)
    }
}

#[cfg(test)]
pub(crate) mod tests;
