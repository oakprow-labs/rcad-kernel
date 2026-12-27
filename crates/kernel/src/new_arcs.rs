//! The new arcs of a boolean: the pieces of the curves where a face of one body
//! meets a face of the other, cut at the new vertices.

use crate::face_pairs::{FacePairError, faces_that_can_meet};
use crate::locate::{foot_on, parameter_on, widened};
use crate::new_vertices::NewVertex;
use crate::{BooleanFault, EntityRef, LocateError, Operand, PointInFace, locate_in_face};
use geometry::{GeometryError, Point3};
use intersect::{
    Contact, IntersectError, IntersectionCurve, PointKind, SurfaceIntersection, intersect_surfaces,
};
use numeric::{Tolerance, coincident};
use topology::{Body, Face, Handle, TopologyError};

/// How many chords measure the length of a piece.
const CHORDS: u32 = 8;

/// A piece of the curve of two faces that is inside both. It is one object,
/// shared by both bodies.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub(crate) struct NewArc {
    /// A face of the first body and a face of the second.
    pub(crate) faces: [Handle<Face>; 2],
    /// The whole curve of the two faces, with its p-curve on each.
    pub(crate) curve: IntersectionCurve,
    /// The arc runs from `from` up to `to`. On a closed curve `to` may be past
    /// the end of the domain, by less than its length or just its length.
    pub(crate) from: f64,
    pub(crate) to: f64,
    /// The vertices at `from` and at `to`, as places in the list that was
    /// given; `None` for a whole closed curve with no vertex on it.
    pub(crate) ends: Option<[usize; 2]>,
    /// The tolerance that the edge of this arc must store so that it reaches
    /// its vertices, if it needs one.
    pub(crate) tolerance: Option<f64>,
}

impl NewArc {
    /// The point at `t`, between `from` and `to`.
    #[cfg(test)]
    pub(crate) fn point(&self, t: f64) -> Result<Point3, GeometryError> {
        point_of(&self.curve, t)
    }
}

/// Why the new arcs were not made.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NewArcError {
    /// What the boolean reports.
    Fault(BooleanFault),
    /// The curves of these two surfaces cannot be had: they are not solved yet,
    /// or not within the tolerance.
    UnsupportedPair {
        first: EntityRef,
        second: EntityRef,
        error: IntersectError,
    },
    /// An internal fault: a piece inside both faces ends where there is no
    /// vertex.
    EndWithoutVertex {
        first: EntityRef,
        second: EntityRef,
        at: Point3,
    },
    /// An internal fault: the middle of a piece is on the boundary of a face,
    /// and not off the other.
    MidpointOnBoundary {
        first: EntityRef,
        second: EntityRef,
        at: Point3,
    },
    /// An internal fault: an odd number of arcs ends at a vertex, so one is
    /// missing. The curves where two boundaries meet close up.
    OddVertex {
        at: Point3,
    },
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
}

impl From<TopologyError> for NewArcError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for NewArcError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<LocateError> for NewArcError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<FacePairError> for NewArcError {
    fn from(e: FacePairError) -> Self {
        match e {
            FacePairError::UnsupportedSurface(face) => {
                Self::Fault(BooleanFault::UnsupportedSurface { face })
            }
            FacePairError::Topology(e) => e.into(),
            FacePairError::Geometry(e) => e.into(),
        }
    }
}

/// A face of each body.
struct Pair<'a> {
    bodies: [&'a Body; 2],
    faces: [Handle<Face>; 2],
    names: [EntityRef; 2],
}

/// A vertex on a curve.
struct Cut {
    parameter: f64,
    vertex: usize,
    /// The tolerance that the arc needs to reach the vertex.
    needs: Option<f64>,
}

/// The point at `t` of a curve, which on a closed one may be a turn past the
/// end of the domain.
fn point_of(curve: &IntersectionCurve, t: f64) -> Result<Point3, GeometryError> {
    let domain = curve.curve.domain();
    let t = if curve.closed && t > domain.end() {
        t - domain.length()
    } else {
        t
    };
    curve.curve.evaluate(t)
}

fn near(a: Point3, b: Point3, tolerance: Tolerance) -> Result<bool, GeometryError> {
    coincident([a.x, a.y, a.z], [b.x, b.y, b.z], tolerance).ok_or(GeometryError::Overflow)
}

/// Whether a piece is kept, from where its midpoint is in each face; `None` if
/// that cannot be told.
fn judged(first: PointInFace, second: PointInFace) -> Option<bool> {
    match (first, second) {
        (PointInFace::Outside, _) | (_, PointInFace::Outside) => Some(false),
        (PointInFace::Inside, PointInFace::Inside) => Some(true),
        _ => None,
    }
}

/// Whether a point of two surfaces is a fault, from its kind and from whether
/// both faces hold it, as [`judged`] tells.
fn refused_point(kind: PointKind, held: Option<bool>) -> bool {
    kind == PointKind::Crossing && held != Some(false)
}

impl Pair<'_> {
    fn places(&self, at: Point3, tolerance: Tolerance) -> Result<[PointInFace; 2], LocateError> {
        let place =
            |side: usize| locate_in_face(self.bodies[side], self.faces[side], at, tolerance);
        Ok([place(0)?, place(1)?])
    }

    /// Whether any of the places along a piece, its ends among them, is inside
    /// both faces.
    fn gets_inside(
        &self,
        curve: &IntersectionCurve,
        from: f64,
        to: f64,
        tolerance: Tolerance,
    ) -> Result<bool, NewArcError> {
        for i in 0..=CHORDS {
            let [a, b] = self.places(point_of(curve, along(from, to, i))?, tolerance)?;
            if judged(a, b) == Some(true) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The vertices that lie on both faces and on `curve`, along it. A vertex
    /// is on the curve if it is strictly within its tolerance of it, or that of
    /// an edge it is on.
    fn cuts(
        &self,
        curve: &IntersectionCurve,
        vertices: &[NewVertex],
        tolerance: Tolerance,
    ) -> Result<Vec<Cut>, NewArcError> {
        let mut cuts = Vec::new();
        for (index, vertex) in vertices.iter().enumerate() {
            let on = [(Operand::First, 0), (Operand::Second, 1)]
                .iter()
                .all(|&(side, i)| vertex.faces.contains(&(side, self.faces[i])));
            if !on {
                continue;
            }
            let own = widened(tolerance, vertex.tolerance)?;
            let mut reach = own;
            for at in &vertex.edges {
                let body = self.bodies[usize::from(at.side == Operand::Second)];
                reach = widened(reach, body.edges().get(at.edge)?.tolerance())?;
            }
            let parameter = match parameter_on(curve.curve.as_ref(), vertex.position, tolerance) {
                // A vertex of the other curve of the pair can be as near to two
                // places of this one.
                Err(LocateError::Geometry(GeometryError::AmbiguousNearest { .. }))
                    if !near(
                        vertex.position,
                        foot_on(curve.curve.as_ref(), vertex.position, tolerance)?,
                        reach,
                    )? =>
                {
                    continue;
                }
                found => found?,
            };
            let foot = curve.curve.evaluate(parameter)?;
            if !near(vertex.position, foot, reach)? {
                continue;
            }
            let needs = (!near(vertex.position, foot, own)?)
                .then(|| (foot - vertex.position).length().next_up());
            cuts.push(Cut {
                parameter,
                vertex: index,
                needs,
            });
        }
        cuts.sort_by(|a, b| a.parameter.total_cmp(&b.parameter));
        Ok(cuts)
    }

    /// The arcs of one curve of the pair. `degrees` counts, for each vertex,
    /// the pieces that end there.
    fn arcs(
        &self,
        curve: &IntersectionCurve,
        vertices: &[NewVertex],
        tolerance: Tolerance,
        arcs: &mut Vec<NewArc>,
        degrees: &mut [usize],
    ) -> Result<(), NewArcError> {
        let cuts = self.cuts(curve, vertices, tolerance)?;
        for (from, to, ends) in pieces(curve, &cuts) {
            if tolerance.is_zero(length(curve, from, to)?) {
                // Its two vertices are as one, so it joins what ends at them.
                if let [Some(a), Some(b)] = ends {
                    degrees[a.vertex] += 1;
                    degrees[b.vertex] += 1;
                }
                continue;
            }
            let at = point_of(curve, from + 0.5 * (to - from))?;
            let [a, b] = self.places(at, tolerance)?;
            let kept = judged(a, b);
            if kept == Some(false) {
                continue;
            }
            let [first, second] = self.names;
            if curve.contact == Contact::Tangent {
                let fault = BooleanFault::TangentContact { first, second };
                return Err(NewArcError::Fault(fault));
            }
            if kept.is_none() {
                // The patch of a surface may reach past its face, which leaves a
                // stub past the last vertex that stays along the boundary.
                let loose = !curve.closed && ends.iter().any(Option::is_none);
                if loose && !self.gets_inside(curve, from, to, tolerance)? {
                    continue;
                }
                return Err(NewArcError::MidpointOnBoundary { first, second, at });
            }
            let ends = match ends {
                [Some(a), Some(b)] => Some([a, b]),
                [None, None] if curve.closed => None,
                [a, _] => {
                    let loose = if a.is_none() { from } else { to };
                    let at = point_of(curve, loose)?;
                    return Err(NewArcError::EndWithoutVertex { first, second, at });
                }
            };
            for cut in ends.into_iter().flatten() {
                degrees[cut.vertex] += 1;
            }
            arcs.push(NewArc {
                faces: self.faces,
                curve: curve.clone(),
                from,
                to,
                ends: ends.map(|[a, b]| [a.vertex, b.vertex]),
                tolerance: ends
                    .into_iter()
                    .flatten()
                    .filter_map(|cut| cut.needs)
                    .reduce(f64::max),
            });
        }
        Ok(())
    }
}

/// A part of a curve between two places where it is cut or ends.
type Piece<'a> = (f64, f64, [Option<&'a Cut>; 2]);

/// The pieces that the cuts make of a curve. On a closed curve the last one
/// runs across the seam to the first cut.
fn pieces<'a>(curve: &IntersectionCurve, cuts: &'a [Cut]) -> Vec<Piece<'a>> {
    let domain = curve.curve.domain();
    let whole = (domain.start(), domain.end(), [None, None]);
    let between = cuts.windows(2).map(|w| {
        let ends = [Some(&w[0]), Some(&w[1])];
        (w[0].parameter, w[1].parameter, ends)
    });
    let (Some(first), Some(last)) = (cuts.first(), cuts.last()) else {
        return vec![whole];
    };
    if curve.closed {
        let to = first.parameter + domain.length();
        let across = (last.parameter, to, [Some(last), Some(first)]);
        between.chain([across]).collect()
    } else {
        let head = (domain.start(), first.parameter, [None, Some(first)]);
        let tail = (last.parameter, domain.end(), [Some(last), None]);
        [head].into_iter().chain(between).chain([tail]).collect()
    }
}

/// The parameter `i` chords along a piece.
fn along(from: f64, to: f64, i: u32) -> f64 {
    if i == CHORDS {
        to
    } else {
        from + (to - from) * f64::from(i) / f64::from(CHORDS)
    }
}

/// The length of a piece, from below, by its chords.
fn length(curve: &IntersectionCurve, from: f64, to: f64) -> Result<f64, GeometryError> {
    let mut sum = 0.0;
    let mut last = point_of(curve, from)?;
    for i in 1..=CHORDS {
        let next = point_of(curve, along(from, to, i))?;
        sum += (next - last).length();
        last = next;
    }
    Ok(sum)
}

/// The arcs of a boolean of `first` and `second`: for each pair of faces that
/// can meet, the pieces of the curves of their surfaces, cut at `vertices`,
/// whose midpoints are inside both faces. A piece shorter than the tolerance
/// (`<`) is none, and nor is one with an end without a vertex that stays on a
/// boundary. They are in the order of the first face's ID, then the
/// second's, then the curve and the parameter on it.
///
/// `vertices` are what [`new_vertices`](crate::new_vertices::new_vertices)
/// gave for these bodies at `tolerance`: it has refused the edges that lie in
/// a face, so faces on one surface do not overlap here and make no arcs.
pub(crate) fn new_arcs(
    first: &Body,
    second: &Body,
    vertices: &[NewVertex],
    tolerance: Tolerance,
) -> Result<Vec<NewArc>, NewArcError> {
    let mut arcs = Vec::new();
    let mut degrees = vec![0; vertices.len()];
    for (a, b) in faces_that_can_meet(first, second, tolerance)? {
        let pair = Pair {
            bodies: [first, second],
            faces: [a, b],
            names: [
                EntityRef::face(first.faces().id(a)?),
                EntityRef::face(second.faces().id(b)?),
            ],
        };
        let surfaces = [first.faces().get(a)?, second.faces().get(b)?].map(|f| f.surface());
        let [one, other] = pair.names;
        let found =
            intersect_surfaces(surfaces[0], surfaces[1], tolerance).map_err(
                |error| match error {
                    IntersectError::BudgetExceeded { .. } => {
                        NewArcError::Fault(BooleanFault::BudgetExceeded {})
                    }
                    IntersectError::Geometry(error) => NewArcError::Geometry(error),
                    error => NewArcError::UnsupportedPair {
                        first: one,
                        second: other,
                        error,
                    },
                },
            )?;
        if let SurfaceIntersection::Coincident { .. } = found {
            continue;
        }
        for point in found.points() {
            let [a, b] = pair.places(point.point, tolerance)?;
            if refused_point(point.kind, judged(a, b)) {
                return Err(NewArcError::Fault(BooleanFault::SingularIntersection {
                    first: one,
                    second: other,
                }));
            }
        }
        for curve in found.curves() {
            pair.arcs(curve, vertices, tolerance, &mut arcs, &mut degrees)?;
        }
    }
    if let Some((vertex, _)) = vertices.iter().zip(degrees).find(|(_, n)| n % 2 == 1) {
        return Err(NewArcError::OddVertex {
            at: vertex.position,
        });
    }
    Ok(arcs)
}

#[cfg(test)]
mod tests;
