//! Parting a face along an arc, with the holes that go to the new piece, and
//! starting a curve inside a face.

use super::corner::is_between;
use super::{SplitFaceError, Work, gap, geometry_of};
use crate::arc_edges::ArcEdge;
use crate::locate::{Boundary, ends_of, locate_within, loops_cross, near_boundary, widened, winds};
use crate::{EntityRef, PointInFace, locate_in_face};
use geometry::Point3;
use numeric::Tolerance;
use topology::{Corner, Face, HalfEdge, Handle, Loop, LoopBoundary, TopologyError};

/// Where an arc parts a loop: the new piece gets the arc from the first corner
/// to the second, and what the loop has from there round to the first.
///
/// If both are one corner, the new piece gets the arc and nothing else if
/// `alone`, and else the whole loop, but not the other side of the arc. A lone
/// vertex has nothing else to give.
#[derive(Clone, Copy)]
pub(super) struct Way {
    pub(super) corners: [Corner; 2],
    /// Whether the arc's curve runs from the first corner to the second.
    pub(super) along: bool,
    pub(super) alone: bool,
}

/// A piece that an arc parted from a face.
pub(super) struct Parted {
    /// The halfedge that runs the way the arc's curve does.
    pub(super) halfedge: Handle<HalfEdge>,
    /// The loop that goes round the new piece.
    pub(super) made: Handle<Loop>,
    /// The holes that went to it.
    pub(super) holes: Vec<Handle<Loop>>,
}

impl Work<'_> {
    /// Parts a face along `arc`, and takes `holes` of it along to the new piece.
    ///
    /// They are joined to the part of the loop that goes there by an edge each,
    /// which is taken out again. So is the spur that tells the two sides of one
    /// corner apart.
    pub(super) fn part(
        &mut self,
        arc: &ArcEdge,
        way: Way,
        holes: &[Handle<Loop>],
    ) -> Result<Parted, SplitFaceError> {
        let side = self.side;
        let shapes = || geometry_of(arc, side);
        let [mut from, mut to] = way.corners;
        let is_lone = matches!(from, Corner::LoneVertex(_));
        let mut spur = None;
        if is_lone || (from == to && !way.alone) {
            let out = self.spur(arc, from)?;
            from = Corner::Before(out);
            if is_lone {
                to = from;
            }
            spur = Some(out);
        }
        let mut joins = Vec::with_capacity(holes.len());
        for &hole in holes {
            let corner = match self.body.loops().get(hole)?.boundary() {
                LoopBoundary::HalfEdges(first) => Corner::Before(first),
                LoopBoundary::Vertex(_) => Corner::LoneVertex(hole),
            };
            let join = self.body.make_edge_kill_hole(to, corner, shapes())?;
            to = Corner::Before(join);
            joins.push(join);
        }
        let cut = self.body.make_edge_face(from, to, shapes(), None)?;
        let mut moved = Vec::with_capacity(joins.len());
        for join in joins {
            moved.push(self.body.kill_edge_make_hole(join)?);
        }
        if let Some(spur) = spur {
            self.body.kill_edge_vertex(spur)?;
        }
        let made = self.loop_of(cut)?;
        Ok(Parted {
            halfedge: if way.along {
                cut
            } else {
                self.turned(arc, cut)?
            },
            made,
            holes: moved,
        })
    }

    /// Undoes [`part`](Self::part) where no hole went along.
    pub(super) fn rejoin(&mut self, parted: &Parted) -> Result<(), TopologyError> {
        let twin = self.body.halfedges().get(parted.halfedge)?.twin();
        let is_made = self.loop_of(parted.halfedge)? == parted.made;
        let out = if is_made { parted.halfedge } else { twin };
        self.body.kill_edge_face(out, None)
    }

    /// Makes an edge from `corner` to a vertex of its own, to be taken out again.
    /// Its shape has no meaning. Returns the halfedge that runs to the vertex.
    pub(super) fn spur(
        &mut self,
        arc: &ArcEdge,
        corner: Corner,
    ) -> Result<Handle<HalfEdge>, SplitFaceError> {
        let at = arc.curve.evaluate(arc.curve.domain().start())?;
        let shapes = geometry_of(arc, self.side);
        Ok(self.body.make_edge_vertex(corner, at, shapes)?)
    }

    /// Makes the vertex where an arc starts that nothing on `face` reaches, and
    /// returns its loop, a hole of the face with no edges. The edge that led to
    /// it from the outer loop is taken out again.
    pub(super) fn start_inside(
        &mut self,
        face: Handle<Face>,
        index: usize,
    ) -> Result<Handle<Loop>, SplitFaceError> {
        let arc = &self.edges[index];
        let [start, _] = self.ends(index);
        if arc.ends.is_none() {
            let surface = self.surface(face)?;
            let pcurve = arc.pcurves[self.side].as_ref();
            let domain = pcurve.domain();
            let from = pcurve.evaluate(domain.start())?;
            let to = pcurve.evaluate(domain.end())?;
            if gap(surface, from, to)? >= self.tolerance.linear() {
                let face = arc.names[self.side];
                return Err(SplitFaceError::NotOnBoundary { face });
            }
        }
        let new = self.new.get(start);
        let stored = new.and_then(|new| new.tolerance);
        let at = match new {
            Some(new) => new.position,
            None => arc.curve.evaluate(arc.curve.domain().start())?,
        };
        let reach = widened(self.tolerance, stored)?;
        let is_inside = locate_in_face(&self.body, face, at, reach)? == PointInFace::Inside;
        if !is_inside || self.vertex(start).is_some() {
            let faces = arc.names;
            return Err(SplitFaceError::NoCorner {
                faces,
                at,
                found: 0,
            });
        }
        let outer = self.body.faces().get(face)?.outer_loop();
        let corner = match self.body.loops().get(outer)?.boundary() {
            LoopBoundary::HalfEdges(first) => Corner::Before(first),
            LoopBoundary::Vertex(_) => Corner::LoneVertex(outer),
        };
        let shapes = geometry_of(arc, self.side);
        let out = self.body.make_edge_vertex(corner, at, shapes)?;
        let twin = self.body.halfedges().get(out)?.twin();
        let vertex = self.body.halfedges().get(twin)?.origin();
        self.body.set_vertex_tolerance(vertex, stored)?;
        if self.vertices.len() <= start {
            self.vertices.resize(start + 1, None);
        }
        self.vertices[start] = Some(vertex);
        Ok(self.body.kill_edge_make_hole(out)?)
    }

    /// Whether `arc`, which starts and ends in `corner`, goes round nothing else
    /// on the side of the halfedge that runs the way its curve does. That is so
    /// if its end is next to its start on that side.
    pub(super) fn is_alone(&self, arc: &ArcEdge, corner: Corner) -> Result<bool, SplitFaceError> {
        let Corner::Before(out) = corner else {
            return Ok(true);
        };
        let face = self.body.faces().get(arc.faces[self.side])?;
        let surface = face.surface();
        let last = if face.same_sense() {
            self.beside(self.body.halfedges().get(out)?.prev(), false, surface)?
        } else {
            self.beside(out, true, surface)?
        };
        let start = self.end(arc, true)?;
        let end = self.end(arc, false)?.way;
        match is_between(start.way, end, last.0, false, self.tolerance)? {
            Some(is_next) => Ok(is_next == face.same_sense()),
            None => Err(SplitFaceError::ClosedAtCorner {
                faces: arc.names,
                at: start.at,
            }),
        }
    }

    /// Those of `holes` that are in the piece that `made` goes round. None of
    /// them has a vertex on it.
    pub(super) fn holes_in(
        &self,
        holes: &[Handle<Loop>],
        made: Handle<Loop>,
        face: EntityRef,
    ) -> Result<Vec<Handle<Loop>>, SplitFaceError> {
        let mut inside = Vec::new();
        for &hole in holes {
            match self.is_in(hole, made)? {
                Some(true) => inside.push(hole),
                Some(false) => {}
                None => return Err(SplitFaceError::FaceHasHoles { face }),
            }
        }
        Ok(inside)
    }

    /// Whether `hole` is inside `made`, from its corners and the middles of its
    /// edges. `None` if the two loops [`touch`](Self::touch), or those places are
    /// not all on one side, or `made` goes round the surface and so has no inside.
    fn is_in(
        &self,
        hole: Handle<Loop>,
        made: Handle<Loop>,
    ) -> Result<Option<bool>, SplitFaceError> {
        if self.goes_round(made)? {
            return Ok(None);
        }
        let face = self.body.loops().get(made)?.face();
        let surface = self.surface(face)?;
        let boundary = Boundary {
            halfedges: self.around(made)?,
            lone: Vec::new(),
        };
        if self.touch(hole, made)? {
            return Ok(None);
        }
        let mut found = None;
        for (point, reach) in self.places_on(hole)? {
            let inside = match locate_within(&self.body, surface, &boundary, point, reach)? {
                PointInFace::Inside => true,
                PointInFace::Outside => false,
                PointInFace::OnEdge(_) | PointInFace::OnVertex(_) => return Ok(None),
            };
            if found.is_some_and(|found| found != inside) {
                return Ok(None);
            }
            found = Some(inside);
        }
        Ok(found)
    }

    /// Whether two loops of one surface, with no vertex in common, cross, or a
    /// corner of either, or the middle of an edge, is strictly closer to the
    /// other than the tolerance (`<`), or than what either stores there.
    pub(super) fn touch(&self, a: Handle<Loop>, b: Handle<Loop>) -> Result<bool, SplitFaceError> {
        let surface = self.surface(self.body.loops().get(a)?.face())?;
        let sides = [self.around(a)?, self.around(b)?];
        let [ones, others] = &sides;
        if loops_cross(&self.body, surface, [ones, others], self.tolerance)? {
            return Ok(true);
        }
        for (bound, halfedges) in [(a, others), (b, ones)] {
            let boundary = Boundary {
                halfedges: halfedges.clone(),
                lone: Vec::new(),
            };
            for (point, reach) in self.places_on(bound)? {
                if near_boundary(&self.body, &boundary, point, reach)?.is_some() {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The start and the middle of each side of a loop, as points of the
    /// surface, or the vertex of one with no sides; and the tolerance at each.
    fn places_on(&self, bound: Handle<Loop>) -> Result<Vec<(Point3, Tolerance)>, SplitFaceError> {
        let entity = self.body.loops().get(bound)?;
        if let LoopBoundary::Vertex(vertex) = entity.boundary() {
            let vertex = self.body.vertices().get(vertex)?;
            let reach = widened(self.tolerance, vertex.tolerance())?;
            return Ok(vec![(vertex.position(), reach)]);
        }
        let surface = self.surface(entity.face())?;
        let mut found = Vec::new();
        for side in self.around(bound)? {
            let halfedge = self.body.halfedges().get(side)?;
            let edge = self.body.edges().get(halfedge.edge())?;
            let vertex = self.body.vertices().get(halfedge.origin())?;
            let pcurve = halfedge.pcurve().ok_or(TopologyError::FreeHalfEdge)?;
            let domain = pcurve.domain();
            let middle = pcurve.evaluate(domain.start() + 0.5 * domain.length())?;
            let (start, _) = ends_of(&self.body, side)?;
            let reach = widened(self.tolerance, edge.tolerance())?;
            let at_start = widened(reach, vertex.tolerance())?;
            for (at, reach) in [(start, at_start), (middle, reach)] {
                found.push((surface.evaluate(at.u, at.v)?, reach));
            }
        }
        Ok(found)
    }

    /// Whether a loop comes back to its start in space, but not in (u, v).
    pub(super) fn goes_round(&self, bound: Handle<Loop>) -> Result<bool, SplitFaceError> {
        let surface = self.surface(self.body.loops().get(bound)?.face())?;
        for side in self.around(bound)? {
            let next = self.body.halfedges().get(side)?.next();
            let marked = self.body.halfedges().get(next)?.collapsed_side().is_some();
            let (_, end) = ends_of(&self.body, side)?;
            let (start, _) = ends_of(&self.body, next)?;
            if !marked && winds(surface, end, start) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
