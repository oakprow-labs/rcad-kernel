//! Parting a face along an arc, with the holes that go to the new piece.

use super::{SplitFaceError, Work, geometry_of};
use crate::arc_edges::ArcEdge;
use crate::locate::{Boundary, ends_of, locate_within, widened, winds};
use crate::{EntityRef, PointInFace};
use geometry::Point3;
use numeric::Tolerance;
use topology::{Corner, HalfEdge, Handle, Loop, LoopBoundary, TopologyError};

/// Where an arc parts a loop: the new piece gets the arc from the first corner
/// to the second, and what the loop has from there round to the first.
#[derive(Clone, Copy)]
pub(super) struct Way {
    pub(super) corners: [Handle<HalfEdge>; 2],
    /// Whether the arc's curve runs from the first corner to the second.
    pub(super) along: bool,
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
    /// which is taken out again.
    pub(super) fn part(
        &mut self,
        arc: &ArcEdge,
        way: Way,
        holes: &[Handle<Loop>],
    ) -> Result<Parted, SplitFaceError> {
        let shapes = || geometry_of(arc, self.side);
        let [from, mut to] = way.corners;
        let mut joins = Vec::with_capacity(holes.len());
        for &hole in holes {
            let corner = match self.body.loops().get(hole)?.boundary() {
                LoopBoundary::HalfEdges(first) => Corner::Before(first),
                LoopBoundary::Vertex(_) => Corner::LoneVertex(hole),
            };
            let before = Corner::Before(to);
            to = self.body.make_edge_kill_hole(before, corner, shapes())?;
            joins.push(to);
        }
        let (from, to) = (Corner::Before(from), Corner::Before(to));
        let cut = self.body.make_edge_face(from, to, shapes(), None)?;
        let mut moved = Vec::with_capacity(joins.len());
        for join in joins {
            moved.push(self.body.kill_edge_make_hole(join)?);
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
    /// edges. `None` if one of them is strictly closer than the tolerance to
    /// `made`, or that the hole stores there, if they are not all on one side,
    /// or if `made` goes round the surface and has no inside.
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
    fn goes_round(&self, bound: Handle<Loop>) -> Result<bool, SplitFaceError> {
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
