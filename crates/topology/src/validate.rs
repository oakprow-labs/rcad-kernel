//! Checks that a [`Body`] is well formed. The Euler operators already keep its
//! structure so; this is a second line of defence.

use crate::{
    Body, BodyKind, Edge, Entities, Face, HalfEdge, Handle, Loop, LoopBoundary, Shell, Vertex,
};
use geometry::{Circle2, Curve2, Ellipse2, Point2, SignedArea, Winding};
use numeric::{Sign, Tolerance, orient2d};
use nurbs::NurbsCurve2;
use records::Curve2Record;
use std::collections::{HashMap, HashSet};
use std::fmt;

/// What [`Body::validate`] found wrong, and where.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ValidationError {
    pub fault: Fault,
    /// The entity where the fault was noticed. If two disagree, either may be
    /// the wrong one.
    pub entity: Entity,
}

/// An entity of any kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Entity {
    Vertex(Handle<Vertex>),
    HalfEdge(Handle<HalfEdge>),
    Edge(Handle<Edge>),
    Loop(Handle<Loop>),
    Face(Handle<Face>),
    Shell(Handle<Shell>),
}

/// A way in which a body can be malformed.
///
/// Non-exhaustive so that new checks are not a breaking change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fault {
    /// It refers to an entity that does not exist.
    DanglingHandle,
    /// A face and its shell, or a loop and its face, do not refer to each
    /// other exactly once.
    OwnerMismatch,
    /// Following `next` from a loop's halfedge does not visit exactly the
    /// loop's halfedges, or `prev` does not lead back.
    LoopNotClosed,
    /// A free halfedge is not followed by a free halfedge that points back
    /// to it, so its cycle does not close.
    BoundaryNotClosed,
    /// Both sides of an edge are free, so no face has it.
    WireEdge,
    /// More than one free halfedge starts at a vertex: two open boundaries
    /// touch there, or one touches itself.
    PinchedBoundary,
    /// A halfedge is not its twin's twin, or is its own.
    TwinNotReciprocal,
    /// An edge and a pair of twins do not refer to each other.
    EdgeMismatch,
    /// Both sides of an edge run the same way, or a halfedge does not end
    /// where the next one starts.
    InconsistentWinding,
    /// A vertex's outgoing halfedge starts elsewhere, or is missing although
    /// the vertex is not the lone vertex of exactly one loop.
    VertexMismatch,
    /// The shell's counts do not satisfy the Euler-Poincaré formula for any
    /// number of handles.
    EulerPoincare,
    /// The faces around a vertex do not form a single fan.
    NonManifoldVertex,
    /// A shell is empty, is in several parts, or shares an edge with another.
    ShellNotConnected,
    /// The vertex is coincident with two others that are not coincident with
    /// each other, each pair compared at the larger of its two tolerances (a
    /// vertex's own is the session's, or its stored value if that is larger).
    CoincidenceNotTransitive,
    /// The vertex has a NaN or infinite coordinate.
    NonFinitePosition,
    /// The linear tolerance stored on the vertex or edge is above the growth
    /// limit, [`Tolerance::max_entity_linear`] of the tolerance the body is
    /// checked with.
    ToleranceTooLoose,
    /// A loop winds the wrong way in its face's (u, v) space for the face's
    /// sense: an outer loop must run anticlockwise about the outward normal,
    /// and a hole clockwise.
    WrongLoopWinding,
    /// A loop of straight p-curves encloses no area, so it has no winding.
    DegenerateLoop,
    /// A loop with an arc or ellipse arc has a signed area no larger than the bound on its
    /// rounding, so it is too thin to judge which way it winds.
    LoopTooThin,
    /// The body is a [`BodyKind::Solid`] and this edge has a free side.
    FreeEdgeOnSolid,
    /// The entity's parents include its own ID.
    SelfParent,
}

impl fmt::Display for ValidationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let fault = match self.fault {
            Fault::DanglingHandle => "refers to an entity that does not exist",
            Fault::OwnerMismatch => "disagrees with its owner",
            Fault::LoopNotClosed => "is not in a closed loop",
            Fault::BoundaryNotClosed => "is not in a closed cycle of free halfedges",
            Fault::WireEdge => "and its twin are both free, so the edge has no face",
            Fault::PinchedBoundary => "starts more than one free halfedge",
            Fault::TwinNotReciprocal => "is not its twin's twin",
            Fault::EdgeMismatch => "edge and halfedges disagree",
            Fault::InconsistentWinding => "does not run opposite to its twin",
            Fault::VertexMismatch => "vertex and what it bounds disagree",
            Fault::EulerPoincare => "does not satisfy the Euler-Poincaré formula",
            Fault::NonManifoldVertex => "has faces in more than one fan",
            Fault::ShellNotConnected => "is not one connected shell",
            Fault::NonFinitePosition => "has a NaN or infinite coordinate",
            Fault::ToleranceTooLoose => "has a tolerance looser than the growth limit allows",
            Fault::WrongLoopWinding => "winds the wrong way for its face's sense",
            Fault::DegenerateLoop => "encloses no area, so has no winding",
            Fault::LoopTooThin => "encloses too little area to judge its winding",
            Fault::FreeEdgeOnSolid => "has a side with no face, but the body is a solid",
            Fault::SelfParent => "names itself as a parent",
            Fault::CoincidenceNotTransitive => {
                "is coincident with two vertices that are not coincident"
            }
        };
        write!(f, "{:?}: {fault}", self.entity)
    }
}

impl std::error::Error for ValidationError {}

impl Body {
    /// Checks everything [`validate_structure`](Self::validate_structure) does,
    /// that a [`BodyKind::Solid`] has no free halfedge, and that each loop of
    /// each face winds the right way in the face's (u, v) space for the face's
    /// [sense](Face::same_sense): an outer loop anticlockwise about the outward
    /// normal, and a hole clockwise. The outward normal (for a sheet, the one
    /// toward its front) is `S_u × S_v` when the sense is `true`, which is
    /// anticlockwise in (u, v); when the sense is `false` every loop must wind
    /// the other way. Reports the first fault found.
    ///
    /// A solid must have no free halfedge: the edge of the first one, in
    /// storage order, is reported with [`Fault::FreeEdgeOnSolid`], before any
    /// winding. A sheet may have free halfedges.
    ///
    /// For finished bodies: one part-built with the Euler operators has faces
    /// with spurs, or edges whose p-curves are for another face, and no
    /// winding to judge; use `validate_structure` for those.
    ///
    /// A loop of straight p-curves is decided exactly, from their (u, v)
    /// positions alone. One that encloses no area at its lowest corner, such
    /// as a spur, fails with [`Fault::DegenerateLoop`]. A loop of one
    /// `Circle2` or `Ellipse2` is judged by the way it turns.
    ///
    /// Any other loop of lines, [`Circle2`](geometry::Circle2) arcs,
    /// [`Ellipse2`](geometry::Ellipse2) arcs and splines
    /// ([`NurbsCurve2`](nurbs::NurbsCurve2)) is judged by its signed area: the
    /// polygon through the starts of its pieces, plus the area between each
    /// arc or spline and its chord, with a bound on rounding (see
    /// [`SignedArea`](geometry::SignedArea)). An area no larger than its bound
    /// fails with [`Fault::LoopTooThin`], so a loop is refused when it cannot
    /// be certified, never judged the wrong way. A spline whose area cannot be
    /// had at all, for overflow or weights too far apart, counts as too thin.
    ///
    /// A loop follows the path along each collapsed side that has a
    /// [marker](crate::CollapsedSideMarker), as one more piece of the loop, of
    /// any of the types above: a curved one adds its area like any other. So a
    /// face that runs from pole to pole, such as a whole sphere, encloses an
    /// area only with its markers. A marker that is missing or the wrong way
    /// round is not always a fault here: with one collapsed side, as on a cone,
    /// the rest of the loop winds the same way without it.
    /// [`validate_geometry`](Self::validate_geometry) finds it.
    ///
    /// Two kinds of loop are skipped, without a fault, because there is nothing
    /// this can decide, so nothing else checks their winding:
    /// - a loop with any p-curve, its markers' included, other than a
    ///   [`Line2`](geometry::Line2), a `Circle2`, an `Ellipse2` or a
    ///   `NurbsCurve2`: an outside type, which has no record and cannot be
    ///   saved;
    /// - the lone vertex of a loop with no edges, which has no extent.
    ///
    /// Does not check curves, p-curves or surfaces against one another: that is
    /// [`validate_geometry`](Self::validate_geometry), which runs this first.
    pub fn validate(&self, tolerance: Tolerance) -> Result<(), ValidationError> {
        self.validate_structure(tolerance)?;
        self.check_kind()?;
        self.check_winding()
    }

    /// Checks every link between entities, the Euler-Poincaré formula for each
    /// shell, that the tolerance stored on each vertex and edge is within the
    /// growth limit, and that coincidence of vertices is transitive. Reports
    /// the first fault found.
    ///
    /// A stored tolerance above [`Tolerance::max_entity_linear`] of `tolerance`
    /// fails with [`Fault::ToleranceTooLoose`], at that vertex or edge. Every
    /// vertex is checked in storage order, then every edge, so a too-loose edge
    /// stored first still comes after a too-loose vertex. This runs after the
    /// positions are known to be finite and before coincidence, which reads
    /// the stored values. A value at the limit passes. The setters keep no
    /// upper limit, because a body does not know the session's tolerance, so
    /// loosening an entity can make a valid body invalid: validate again.
    ///
    /// Two vertices coincide when they are strictly closer than the larger of
    /// their effective tolerances: the session's `tolerance`, widened to the
    /// stored value of the vertex if that is larger. An edge's stored value
    /// does not change this. If a vertex coincides with two others that do not
    /// coincide with each other, the fault is [`Fault::CoincidenceNotTransitive`]
    /// at the first such vertex, loosest first and, among equal tolerances, in
    /// storage order. With one tolerance throughout, that is storage order.
    ///
    /// A free halfedge (see [`HalfEdge`]) must be in a closed cycle of free
    /// halfedges, its twin must be on a face, and at most one free halfedge
    /// starts at a vertex. Each cycle of free halfedges counts as one more
    /// face in the Euler-Poincaré formula, `V - E + F + B - (L - F) - 2(S - G)
    /// = 0`, in the shell of the face beside it.
    ///
    /// Does not read the body's [kind](Body::kind), so a solid can be built, or
    /// opened, face by face.
    ///
    /// Does not check curves, p-curves or surfaces, or which way a loop winds:
    /// the Euler operators keep a body sound in this sense at every step, but
    /// a body part-built with them has no winding to check yet. For a finished
    /// body, use [`validate`](Self::validate).
    ///
    /// Reads the parents only to refuse an entity that names itself, with
    /// [`Fault::SelfParent`]; that is checked after the links are followed and
    /// before anything else.
    pub fn validate_structure(&self, tolerance: Tolerance) -> Result<(), ValidationError> {
        // In this order because each check relies on those before it.
        self.check_handles()?;
        self.check_parents()?;
        self.check_owners()?;
        self.check_loops()?;
        self.check_edges()?;
        self.check_euler_poincare()?;
        self.check_pinched_boundaries()?;
        self.check_fans()?;
        self.check_shells_connected()?;
        self.check_finite()?;
        let effective = self.check_tolerances(tolerance)?;
        self.check_coincidence(&effective)
    }

    /// The only thing read from the parents: that none is its own entity's ID.
    fn check_parents(&self) -> Result<(), ValidationError> {
        let found = self
            .vertices
            .self_parented()
            .map(Entity::Vertex)
            .or_else(|| self.halfedges.self_parented().map(Entity::HalfEdge))
            .or_else(|| self.edges.self_parented().map(Entity::Edge))
            .or_else(|| self.loops.self_parented().map(Entity::Loop))
            .or_else(|| self.faces.self_parented().map(Entity::Face))
            .or_else(|| self.shells.self_parented().map(Entity::Shell));
        match found {
            Some(entity) => Err(ValidationError {
                fault: Fault::SelfParent,
                entity,
            }),
            None => Ok(()),
        }
    }

    fn check_handles(&self) -> Result<(), ValidationError> {
        for (handle, vertex) in self.vertices.iter() {
            if let Some(outgoing) = vertex.outgoing {
                follow(&self.halfedges, outgoing, Entity::Vertex(handle))?;
            }
        }
        for (handle, halfedge) in self.halfedges.iter() {
            let holder = Entity::HalfEdge(handle);
            follow(&self.vertices, halfedge.origin, holder)?;
            for other in [halfedge.twin, halfedge.next, halfedge.prev] {
                follow(&self.halfedges, other, holder)?;
            }
            follow(&self.edges, halfedge.edge, holder)?;
            if let Some(bound) = halfedge.parent_loop() {
                follow(&self.loops, bound, holder)?;
            }
        }
        for (handle, edge) in self.edges.iter() {
            follow(&self.halfedges, edge.halfedge, Entity::Edge(handle))?;
        }
        for (handle, bound) in self.loops.iter() {
            let holder = Entity::Loop(handle);
            follow(&self.faces, bound.face, holder)?;
            match bound.boundary {
                LoopBoundary::Vertex(vertex) => {
                    follow(&self.vertices, vertex, holder)?;
                }
                LoopBoundary::HalfEdges(first) => {
                    follow(&self.halfedges, first, holder)?;
                }
            }
        }
        for (handle, face) in self.faces.iter() {
            let holder = Entity::Face(handle);
            follow(&self.shells, face.shell, holder)?;
            for bound in loops_of(face) {
                follow(&self.loops, bound, holder)?;
            }
        }
        for (handle, shell) in self.shells.iter() {
            for &face in &shell.faces {
                follow(&self.faces, face, Entity::Shell(handle))?;
            }
        }
        Ok(())
    }

    fn check_owners(&self) -> Result<(), ValidationError> {
        let mut faces = HashSet::new();
        for (handle, shell) in self.shells.iter() {
            for &listed in &shell.faces {
                let entity = Entity::Face(listed);
                let owner = follow(&self.faces, listed, entity)?.shell;
                let once = faces.insert(listed);
                require(owner == handle && once, Fault::OwnerMismatch, entity)?;
            }
        }
        let mut loops = HashSet::new();
        for (handle, face) in self.faces.iter() {
            let listed = faces.contains(&handle);
            require(listed, Fault::OwnerMismatch, Entity::Face(handle))?;
            for listed in loops_of(face) {
                let entity = Entity::Loop(listed);
                let owner = follow(&self.loops, listed, entity)?.face;
                let once = loops.insert(listed);
                require(owner == handle && once, Fault::OwnerMismatch, entity)?;
            }
        }
        for (handle, _) in self.loops.iter() {
            let listed = loops.contains(&handle);
            require(listed, Fault::OwnerMismatch, Entity::Loop(handle))?;
        }
        Ok(())
    }

    /// That every halfedge is in the cycle of its loop, and every vertex
    /// without edges is the boundary of one loop.
    fn check_loops(&self) -> Result<(), ValidationError> {
        let mut visited = HashSet::new();
        let mut lone = HashSet::new();
        for (handle, bound) in self.loops.iter() {
            match bound.boundary {
                LoopBoundary::Vertex(vertex) => {
                    let once = lone.insert(vertex);
                    require(once, Fault::VertexMismatch, Entity::Vertex(vertex))?;
                }
                LoopBoundary::HalfEdges(first) => {
                    let mut at = first;
                    loop {
                        let entity = Entity::HalfEdge(at);
                        let halfedge = follow(&self.halfedges, at, entity)?;
                        // Also ends a walk that never returns to `first`.
                        let once = visited.insert(at);
                        let here = halfedge.parent_loop() == Some(handle);
                        require(here && once, Fault::LoopNotClosed, entity)?;
                        at = halfedge.next;
                        if at == first {
                            break;
                        }
                    }
                }
            }
        }
        for (handle, halfedge) in self.halfedges.iter() {
            let entity = Entity::HalfEdge(handle);
            let next = follow(&self.halfedges, halfedge.next, entity)?;
            if halfedge.parent_loop().is_none() {
                // `next` then maps the free halfedges one to one into
                // themselves, so they fall into closed cycles.
                let closed = next.parent_loop().is_none() && next.prev == handle;
                require(closed, Fault::BoundaryNotClosed, entity)?;
                continue;
            }
            let closed = visited.contains(&handle) && next.prev == handle;
            require(closed, Fault::LoopNotClosed, entity)?;
        }
        for (handle, vertex) in self.vertices.iter() {
            let matches = vertex.outgoing.is_none() == lone.contains(&handle);
            require(matches, Fault::VertexMismatch, Entity::Vertex(handle))?;
        }
        Ok(())
    }

    fn check_edges(&self) -> Result<(), ValidationError> {
        for (handle, halfedge) in self.halfedges.iter() {
            let entity = Entity::HalfEdge(handle);
            let twin = follow(&self.halfedges, halfedge.twin, entity)?;
            let reciprocal = twin.twin == handle && halfedge.twin != handle;
            require(reciprocal, Fault::TwinNotReciprocal, entity)?;

            let wire = halfedge.parent_loop().is_none() && twin.parent_loop().is_none();
            require(!wire, Fault::WireEdge, entity)?;

            let edge = follow(&self.edges, halfedge.edge, entity)?;
            let paired = twin.edge == halfedge.edge
                && (edge.halfedge == handle || edge.halfedge == halfedge.twin);
            require(paired, Fault::EdgeMismatch, entity)?;

            let next = follow(&self.halfedges, halfedge.next, entity)?;
            let opposite = next.origin == twin.origin;
            require(opposite, Fault::InconsistentWinding, entity)?;

            let origin = follow(&self.vertices, halfedge.origin, entity)?;
            let has_edges = origin.outgoing.is_some();
            let origin = Entity::Vertex(halfedge.origin);
            require(has_edges, Fault::VertexMismatch, origin)?;
        }
        for (handle, edge) in self.edges.iter() {
            let entity = Entity::Edge(handle);
            let halfedge = follow(&self.halfedges, edge.halfedge, entity)?;
            require(halfedge.edge == handle, Fault::EdgeMismatch, entity)?;
        }
        for (handle, vertex) in self.vertices.iter() {
            if let Some(outgoing) = vertex.outgoing {
                let entity = Entity::Vertex(handle);
                let origin = follow(&self.halfedges, outgoing, entity)?.origin;
                require(origin == handle, Fault::VertexMismatch, entity)?;
            }
        }
        Ok(())
    }

    /// `V - E + F + B - (L - F) - 2(S - G) = 0` for each shell, where the
    /// number of handles `G` is not stored and may be any whole number from 0,
    /// and `B` is the number of cycles of free halfedges.
    fn check_euler_poincare(&self) -> Result<(), ValidationError> {
        // A free halfedge is counted in the shell of the face beside it, and
        // a cycle in the shell of its first halfedge in storage order.
        let mut free: HashMap<Handle<Shell>, (usize, usize)> = HashMap::new();
        let mut seen = HashSet::new();
        for (handle, halfedge) in self.halfedges.iter() {
            if halfedge.parent_loop().is_some() {
                continue;
            }
            let entity = Entity::HalfEdge(handle);
            let twin = follow(&self.halfedges, halfedge.twin, entity)?;
            let Some(beside) = twin.parent_loop() else {
                return Err(ValidationError {
                    fault: Fault::WireEdge,
                    entity,
                });
            };
            let face = follow(&self.loops, beside, entity)?.face;
            let shell = follow(&self.faces, face, entity)?.shell;
            let counts = free.entry(shell).or_insert((0, 0));
            counts.0 += 1;
            if seen.insert(handle) {
                counts.1 += 1;
                let mut at = halfedge.next;
                while seen.insert(at) {
                    at = follow(&self.halfedges, at, entity)?.next;
                }
            }
        }
        for (handle, shell) in self.shells.iter() {
            let entity = Entity::Shell(handle);
            let (open, cycles) = free.get(&handle).copied().unwrap_or((0, 0));
            let (mut loops, mut halfedges) = (0, 0);
            let mut vertices = HashSet::new();
            for &face in &shell.faces {
                for bound in loops_of(follow(&self.faces, face, entity)?) {
                    loops += 1;
                    if let LoopBoundary::Vertex(vertex) =
                        follow(&self.loops, bound, entity)?.boundary
                    {
                        vertices.insert(vertex);
                    }
                    for halfedge in self.cycle(bound)? {
                        halfedges += 1;
                        vertices.insert(follow(&self.halfedges, halfedge, entity)?.origin);
                    }
                }
            }
            // Twice V + 2F + B and twice E + L + 2, which keeps everything
            // whole and positive. The first is smaller by 4G.
            let gained = 2 * vertices.len() + 4 * shell.faces.len() + 2 * cycles;
            let lost = halfedges + open + 2 * loops + 4;
            let holds = gained <= lost && (lost - gained) % 4 == 0;
            require(holds, Fault::EulerPoincare, entity)?;
        }
        Ok(())
    }

    /// That at most one free halfedge starts at each vertex.
    fn check_pinched_boundaries(&self) -> Result<(), ValidationError> {
        let mut starting_at = HashMap::new();
        for (_, halfedge) in self.halfedges.iter() {
            if halfedge.parent_loop().is_none() {
                *starting_at.entry(halfedge.origin).or_insert(0) += 1;
            }
        }
        for (handle, _) in self.vertices.iter() {
            let single = starting_at.get(&handle).is_none_or(|&count| count <= 1);
            require(single, Fault::PinchedBoundary, Entity::Vertex(handle))?;
        }
        Ok(())
    }

    fn check_fans(&self) -> Result<(), ValidationError> {
        let mut starting_at = HashMap::new();
        for (_, halfedge) in self.halfedges.iter() {
            *starting_at.entry(halfedge.origin).or_insert(0) += 1;
        }
        for (handle, vertex) in self.vertices.iter() {
            let Some(first) = vertex.outgoing else {
                continue;
            };
            let entity = Entity::Vertex(handle);
            let (mut at, mut fan) = (first, 0);
            loop {
                fan += 1;
                let twin = follow(&self.halfedges, at, entity)?.twin;
                at = follow(&self.halfedges, twin, entity)?.next;
                if at == first {
                    break;
                }
            }
            let single = starting_at.get(&handle) == Some(&fan);
            require(single, Fault::NonManifoldVertex, entity)?;
        }
        Ok(())
    }

    fn check_shells_connected(&self) -> Result<(), ValidationError> {
        for (handle, shell) in self.shells.iter() {
            let entity = Entity::Shell(handle);
            let mut pending: Vec<_> = shell.faces.first().copied().into_iter().collect();
            let mut reached: HashSet<_> = pending.iter().copied().collect();
            while let Some(face) = pending.pop() {
                let face = follow(&self.faces, face, entity)?;
                require(face.shell == handle, Fault::ShellNotConnected, entity)?;
                for bound in loops_of(face) {
                    for halfedge in self.cycle(bound)? {
                        let twin = follow(&self.halfedges, halfedge, entity)?.twin;
                        let twin = follow(&self.halfedges, twin, entity)?;
                        // No face is across an open edge.
                        let Some(across) = twin.parent_loop() else {
                            continue;
                        };
                        let across = follow(&self.loops, across, entity)?.face;
                        if reached.insert(across) {
                            pending.push(across);
                        }
                    }
                }
            }
            let connected = !reached.is_empty() && reached.len() == shell.faces.len();
            require(connected, Fault::ShellNotConnected, entity)?;
        }
        Ok(())
    }

    fn check_finite(&self) -> Result<(), ValidationError> {
        for (handle, vertex) in self.vertices.iter() {
            let entity = Entity::Vertex(handle);
            require(
                vertex.position.is_finite(),
                Fault::NonFinitePosition,
                entity,
            )?;
        }
        Ok(())
    }

    /// That each stored tolerance, if any, is at most the growth limit under
    /// `tolerance`: every vertex in storage order, then every edge. A value
    /// that is not positive and finite is refused too, though neither the
    /// setters nor a record can make one.
    ///
    /// Gives each vertex's effective tolerance, in storage order: the session's
    /// widened to the vertex's stored value by
    /// [`Tolerance::with_linear_at_least`], which is the session's itself, bit
    /// for bit, when there is none or it is not larger.
    fn check_tolerances(&self, tolerance: Tolerance) -> Result<Vec<Tolerance>, ValidationError> {
        let limit = tolerance.max_entity_linear();
        let within = |stored: Option<f64>| match stored {
            None => true,
            Some(x) => x > 0.0 && x.is_finite() && x <= limit,
        };
        let mut effective = Vec::new();
        for (handle, vertex) in self.vertices.iter() {
            let entity = Entity::Vertex(handle);
            require(within(vertex.tolerance), Fault::ToleranceTooLoose, entity)?;
            effective.push(match vertex.tolerance {
                None => tolerance,
                // `within` has passed `x`, so this cannot fail; the error arm
                // is defence in depth, not a path the API can reach.
                Some(x) => tolerance
                    .with_linear_at_least(x)
                    .map_err(|_| ValidationError {
                        fault: Fault::ToleranceTooLoose,
                        entity,
                    })?,
            });
        }
        for (handle, edge) in self.edges.iter() {
            let entity = Entity::Edge(handle);
            require(within(edge.tolerance), Fault::ToleranceTooLoose, entity)?;
        }
        Ok(effective)
    }

    /// That every vertex's coincident neighbours are coincident with each
    /// other. `effective` is each vertex's tolerance, in storage order (see
    /// `check_tolerances`). A pair is coincident at the larger of its two (see
    /// [`at_larger`]), strictly. The fault is at the first vertex where they
    /// are not, taking vertices loosest first, ties in storage order; with one
    /// tolerance that is storage order.
    ///
    /// Vertices at the same position with the same tolerance have the same
    /// neighbours, so only the first of each is checked. Vertices at one
    /// position with different tolerances are coincident with each other, and
    /// are kept apart. Call an entry *simplicial* when its coincident
    /// neighbours are all coincident with each other. Once `s` is found
    /// simplicial, a neighbour `c` of `s` is simplicial exactly when it has as
    /// many neighbours as `s`: `c` is coincident with all of `s`'s
    /// neighbourhood, so its own includes it, and if `c` is simplicial its
    /// neighbourhood, which includes `s`, is inside `s`'s. This is a fact about
    /// any symmetric relation, so it does not need the radii to be equal. So
    /// only entries no simplicial entry has covered are checked pair by pair.
    ///
    /// The cost of those checks stays a constant times the coincident pairs
    /// because of the order. An entry `m` is checked pair by pair only if no
    /// entry before it was simplicial with `m` as a neighbour, so none of its
    /// neighbours was handled before it; with the loosest first, each neighbour
    /// `a` of `m` then has a tolerance `r_a <= r_m` and lies within `r_m` of
    /// it. Two such entries `m` and `m'` that share the neighbour `a` are not
    /// coincident with each other, or the earlier of them, found simplicial,
    /// would have covered the later. So they are at least `max(r_m, r_m')`
    /// apart, which is more than either distance to `a`. Then `m m'` is the
    /// longest side of the triangle `a m m'`, and the angle at `a` is over 60
    /// degrees. Seen from `a`, at most 12 such entries fit (and one only, if
    /// one is at `a`), so each pairwise check is paid for by a bounded number
    /// of coincident pairs. Taken in storage order instead, one loose vertex
    /// could be next to as many as `(r_a / r_m)^3` tight entries that are all
    /// apart from one another. The grid below is as wide as the loosest vertex
    /// needs, which the growth limit bounds, so a query near a loose vertex can
    /// visit up to 1000 times the candidates it would with one tolerance. Every
    /// decision is still `coincides_with`.
    fn check_coincidence(&self, effective: &[Tolerance]) -> Result<(), ValidationError> {
        struct Entry {
            handle: Handle<Vertex>,
            point: geometry::Point3,
            tolerance: Tolerance,
        }
        let mut seen = HashSet::new();
        let mut entries: Vec<Entry> = self
            .vertices
            .iter()
            .zip(effective)
            .filter(|((_, v), t)| seen.insert((position_key(v.position), t.linear().to_bits())))
            .map(|((handle, v), &tolerance)| Entry {
                handle,
                point: v.position,
                tolerance,
            })
            .collect();
        // Loosest first; the sort is stable, so ties keep storage order.
        entries.sort_by(|a, b| b.tolerance.linear().total_cmp(&a.tolerance.linear()));
        let points: Vec<_> = entries.iter().map(|e| e.point).collect();
        // The loosest comes first. With no vertex there is nothing to find.
        let widest = entries.first().map_or(0.0, |e| e.tolerance.linear());
        let grid = Grid::new(&points, widest);
        let coincident = |a: usize, b: usize| {
            let at = at_larger(entries[a].tolerance, entries[b].tolerance);
            points[a].coincides_with(points[b], at)
        };
        // For an entry next to a simplicial one, how many neighbours that one
        // has.
        let mut covered: Vec<Option<usize>> = vec![None; points.len()];
        let mut near = Vec::new();
        for (middle, &point) in points.iter().enumerate() {
            near.clear();
            grid.visit_near(point, |b| {
                if b != middle && coincident(middle, b) {
                    near.push(b);
                }
            });
            let simplicial = match covered[middle] {
                Some(count) => near.len() == count,
                None => near
                    .iter()
                    .enumerate()
                    .all(|(i, &a)| near[i + 1..].iter().all(|&b| coincident(a, b))),
            };
            let entity = Entity::Vertex(entries[middle].handle);
            require(simplicial, Fault::CoincidenceNotTransitive, entity)?;
            if covered[middle].is_none() {
                for &b in &near {
                    covered[b] = Some(near.len());
                }
            }
        }
        Ok(())
    }

    /// That a solid has no free halfedge. Runs after the structure is checked,
    /// so every link is live.
    fn check_kind(&self) -> Result<(), ValidationError> {
        if self.kind != BodyKind::Solid {
            return Ok(());
        }
        match self
            .halfedges
            .iter()
            .find(|(_, halfedge)| halfedge.parent_loop().is_none())
        {
            Some((_, free)) => Err(ValidationError {
                fault: Fault::FreeEdgeOnSolid,
                entity: Entity::Edge(free.edge),
            }),
            None => Ok(()),
        }
    }

    /// That each loop winds the way its face's sense says.
    fn check_winding(&self) -> Result<(), ValidationError> {
        for (_, face) in self.faces.iter() {
            for (index, bound) in loops_of(face).enumerate() {
                let Some(found) = self.winding(bound)? else {
                    continue;
                };
                // The first loop yielded is the outer one. An outer loop
                // winds anticlockwise when the sense is true, a hole the
                // other way, and a false sense swaps both.
                let anticlockwise = (index == 0) == face.same_sense;
                let entity = Entity::Loop(bound);
                let wanted = if anticlockwise {
                    Winding::CounterClockwise
                } else {
                    Winding::Clockwise
                };
                require(found == wanted, Fault::WrongLoopWinding, entity)?;
            }
        }
        Ok(())
    }

    /// Which way a loop winds in (u, v), or `None` for a loop this cannot
    /// decide, which is for the caller to skip. See
    /// [`validate_winding`](Self::validate_winding).
    fn winding(&self, bound: Handle<Loop>) -> Result<Option<Winding>, ValidationError> {
        let entity = Entity::Loop(bound);
        let cycle = self.cycle(bound)?;
        let mut corners = Vec::with_capacity(cycle.len());
        let mut all_lines = true;
        let mut skipped = false;
        let mut chords = Vec::new();
        for &handle in &cycle {
            let entity = Entity::HalfEdge(handle);
            let halfedge = follow(&self.halfedges, handle, entity)?;
            let edge = follow(&self.edges, halfedge.edge, entity)?;
            let pcurve = halfedge.pcurve().ok_or(ValidationError {
                fault: Fault::LoopNotClosed,
                entity,
            })?;
            // The p-curve has the edge's parameter, so a halfedge running
            // against the edge starts at the end of its domain.
            let domain = pcurve.domain();
            let at = if edge.halfedge == handle {
                domain.start()
            } else {
                domain.end()
            };
            let no_position = |_| ValidationError {
                fault: Fault::NonFinitePosition,
                entity,
            };
            let start = pcurve.evaluate(at).map_err(no_position)?;
            // The path along a collapsed side is one more piece of the loop,
            // just before this one.
            if let Some(marker) = halfedge.collapsed_side() {
                let (entry, _) = marker.entry_and_exit();
                let first = marker.pcurve().evaluate(entry).map_err(no_position)?;
                corners.push([first.u, first.v]);
                match Curve2Record::of(marker.pcurve()) {
                    Some(Curve2Record::Line2 { .. }) => {}
                    Some(
                        Curve2Record::Circle2 { .. }
                        | Curve2Record::Ellipse2 { .. }
                        | Curve2Record::NurbsCurve2 { .. },
                    ) => {
                        if let Some(area) = chord_area(marker.pcurve()) {
                            all_lines = false;
                            chords.push(if marker.is_reversed() {
                                area.reversed()
                            } else {
                                area
                            });
                        }
                    }
                    None => skipped = true,
                }
            }
            // With a marker, the arc of a loop of one need not be a full turn.
            let closed_edge = cycle.len() == 1 && halfedge.collapsed_side().is_none();
            match Curve2Record::of(pcurve) {
                Some(Curve2Record::Line2 { .. }) => {}
                Some(Curve2Record::Circle2 { winding, .. }) if closed_edge => {
                    // A closed edge on a circle: it winds as the circle
                    // turns, which a halfedge against the edge reverses.
                    return Ok(Some(along(winding, edge.halfedge == handle)));
                }
                Some(Curve2Record::Ellipse2 {
                    start: first,
                    quarter,
                    ..
                }) if closed_edge => {
                    // The same for an ellipse, which turns from `first`
                    // towards `quarter`.
                    let turn =
                        match orient2d([0.0, 0.0], [first.u, first.v], [quarter.u, quarter.v]) {
                            Some(Sign::Positive) => Winding::CounterClockwise,
                            Some(Sign::Negative) => Winding::Clockwise,
                            // Not from an accepted `Ellipse2`.
                            _ => {
                                return Err(ValidationError {
                                    fault: Fault::DegenerateLoop,
                                    entity: Entity::Loop(bound),
                                });
                            }
                        };
                    return Ok(Some(along(turn, edge.halfedge == handle)));
                }
                Some(
                    Curve2Record::Circle2 { .. }
                    | Curve2Record::Ellipse2 { .. }
                    | Curve2Record::NurbsCurve2 { .. },
                ) => {
                    if let Some(area) = chord_area(pcurve) {
                        all_lines = false;
                        chords.push(if edge.halfedge == handle {
                            area
                        } else {
                            area.reversed()
                        });
                    }
                }
                None => skipped = true,
            }
            corners.push([start.u, start.v]);
        }
        if cycle.is_empty() || skipped {
            return Ok(None);
        }
        if !all_lines {
            // The area of the polygon through the starts of the pieces, and
            // of the piece between each curved one and its chord. Summed in
            // this order, so the bound follows it.
            let polygon: Vec<_> = corners.iter().map(|c| Point2::new(c[0], c[1])).collect();
            let area = chords
                .into_iter()
                .fold(SignedArea::polygon(&polygon), SignedArea::plus);
            return match area.winding() {
                Some(winding) => Ok(Some(winding)),
                None => Err(ValidationError {
                    fault: Fault::LoopTooThin,
                    entity,
                }),
            };
        }
        // For a simple polygon, the corner with the lowest v, and of those
        // the lowest u, is on the convex hull, so the polygon turns there the
        // way it winds as a whole. Both neighbours are strictly later in this
        // order, so they lie in one open half-plane from the corner: the turn
        // is straight only if they lie on one ray, and then the polygon
        // doubles back on itself, and has no winding. Repeated corners from
        // zero-length edges are skipped. The rule needs a simple polygon;
        // nothing yet checks that p-curves do not cross. The sign of the
        // single determinant `orient2d` is
        // exact, where the sign of the polygon's area summed in `f64` is
        // not: the sum rounds, and a thin sliver is lost in it.
        let n = corners.len();
        // `+ 0.0` turns -0.0 into 0.0: `total_cmp` sorts -0.0 below 0.0, which
        // could pick a collinear corner at the same height.
        let key = |x: f64| x + 0.0;
        let lowest = (0..n)
            .min_by(|&i, &j| {
                let (a, b) = (corners[i], corners[j]);
                key(a[1])
                    .total_cmp(&key(b[1]))
                    .then(key(a[0]).total_cmp(&key(b[0])))
            })
            .unwrap_or(0);
        let corner = corners[lowest];
        let different = |step: &dyn Fn(usize) -> usize| {
            (1..n)
                .map(|k| corners[step(k)])
                .find(|&other| other != corner)
        };
        let next = different(&|k| (lowest + k) % n);
        let previous = different(&|k| (lowest + n - k) % n);
        let degenerate = ValidationError {
            fault: Fault::DegenerateLoop,
            entity,
        };
        // No other corner: all the same point, so there is nothing to wind.
        let (Some(previous), Some(next)) = (previous, next) else {
            return Err(degenerate);
        };
        match orient2d(previous, corner, next) {
            Some(Sign::Positive) => Ok(Some(Winding::CounterClockwise)),
            Some(Sign::Negative) => Ok(Some(Winding::Clockwise)),
            Some(Sign::Zero) => Err(degenerate),
            // A NaN or infinite coordinate; `evaluate` refuses those, but
            // not every p-curve might.
            None => Err(ValidationError {
                fault: Fault::NonFinitePosition,
                entity,
            }),
        }
    }

    /// The halfedges of a loop that is known to close; none for a lone vertex.
    fn cycle(&self, bound: Handle<Loop>) -> Result<Vec<Handle<HalfEdge>>, ValidationError> {
        let entity = Entity::Loop(bound);
        let mut cycle = Vec::new();
        if let LoopBoundary::HalfEdges(first) = follow(&self.loops, bound, entity)?.boundary {
            let mut at = first;
            loop {
                cycle.push(at);
                at = follow(&self.halfedges, at, entity)?.next;
                if at == first {
                    break;
                }
            }
        }
        Ok(cycle)
    }
}

fn loops_of(face: &Face) -> impl Iterator<Item = Handle<Loop>> {
    [face.outer].into_iter().chain(face.inner.iter().copied())
}

/// The entity `handle` refers to, or a fault at `holder`.
pub(crate) fn follow<T>(
    entities: &Entities<T>,
    handle: Handle<T>,
    holder: Entity,
) -> Result<&T, ValidationError> {
    entities.get(handle).map_err(|_| ValidationError {
        fault: Fault::DanglingHandle,
        entity: holder,
    })
}

fn require(holds: bool, fault: Fault, entity: Entity) -> Result<(), ValidationError> {
    if holds {
        Ok(())
    } else {
        Err(ValidationError { fault, entity })
    }
}

/// A position's coordinates, with `-0.0` taken as `0.0`: equal keys for equal
/// positions.
fn position_key(p: geometry::Point3) -> [u64; 3] {
    let bits = |c: f64| if c == 0.0 { 0 } else { c.to_bits() };
    [bits(p.x), bits(p.y), bits(p.z)]
}

/// The tolerance a pair is compared at: the larger of the two linear values,
/// which is one of them, not a sum and not rounded. Symmetric. The angular
/// value is not used. A vertex and the end of an edge's curve are compared the
/// same way, at the larger of the vertex's and the edge's.
pub(crate) fn at_larger(a: Tolerance, b: Tolerance) -> Tolerance {
    if b.linear() > a.linear() { b } else { a }
}

/// Points in cells of a grid `2 * linear` wide, to find those that could be
/// closer than `linear` to a point: those in the same or neighbouring cells.
/// `linear` is the largest tolerance of any vertex, so that two points closer
/// than the larger of their two are at most a cell apart.
///
/// Two points closer than `linear` are at most one cell apart on each axis.
/// Where a coordinate is under `2^52 * linear`, dividing it by the cell width
/// is off by at most a quarter cell, so the cells of two such points differ by
/// under one. Beyond that, neighbouring coordinates are at least `linear`
/// apart, so close points share a coordinate and so a cell. Cells are keyed by
/// the bits of the floored quotient, so no cast can saturate and merge them.
struct Grid {
    width: f64,
    cells: HashMap<[u64; 3], Vec<usize>>,
}

impl Grid {
    fn new(points: &[geometry::Point3], linear: f64) -> Self {
        let mut grid = Self {
            width: 2.0 * linear,
            cells: HashMap::new(),
        };
        for (i, &p) in points.iter().enumerate() {
            let key = Self::key(grid.cell(p));
            grid.cells.entry(key).or_default().push(i);
        }
        grid
    }

    fn cell(&self, p: geometry::Point3) -> [f64; 3] {
        let index = |c: f64| {
            let q = (c / self.width).floor();
            // -0.0 and 0.0 are one cell.
            if q == 0.0 { 0.0 } else { q }
        };
        [index(p.x), index(p.y), index(p.z)]
    }

    fn key(cell: [f64; 3]) -> [u64; 3] {
        cell.map(f64::to_bits)
    }

    /// Calls `visit` with every point in `p`'s cell or a neighbouring one,
    /// once each.
    fn visit_near(&self, p: geometry::Point3, mut visit: impl FnMut(usize)) {
        let centre = self.cell(p);
        let mut seen = Vec::with_capacity(27);
        for dx in [-1.0, 0.0, 1.0] {
            for dy in [-1.0, 0.0, 1.0] {
                for dz in [-1.0, 0.0, 1.0] {
                    // Far out, q + 1 can round to q; visit each cell once.
                    let near = Self::key([centre[0] + dx, centre[1] + dy, centre[2] + dz]);
                    if seen.contains(&near) {
                        continue;
                    }
                    seen.push(near);
                    self.cells
                        .get(&near)
                        .into_iter()
                        .flatten()
                        .for_each(|&b| visit(b));
                }
            }
        }
    }
}

/// The signed area between a curved p-curve and its chord, run along its
/// domain. `None` for one that has none to add: a straight line, or a type this
/// cannot judge, which has no record either.
fn chord_area(pcurve: &(dyn Curve2 + Send + Sync)) -> Option<SignedArea> {
    let any = pcurve.as_any();
    if let Some(circle) = any.downcast_ref::<Circle2>() {
        return Some(circle.chord_area());
    }
    if let Some(ellipse) = any.downcast_ref::<Ellipse2>() {
        return Some(ellipse.chord_area());
    }
    // An area that cannot be had, for overflow or weights too far apart,
    // refuses: it is never misjudged.
    any.downcast_ref::<NurbsCurve2>().map(|spline| {
        spline
            .chord_area()
            .unwrap_or(SignedArea::new(f64::NAN, f64::INFINITY))
    })
}

/// The way a loop winds, given the way its one edge turns and whether the
/// halfedge runs along the edge.
fn along(turn: Winding, forward: bool) -> Winding {
    match (turn, forward) {
        (Winding::CounterClockwise, true) | (Winding::Clockwise, false) => {
            Winding::CounterClockwise
        }
        _ => Winding::Clockwise,
    }
}

/// Every pair of `points`, `(a, b)` with `a < b`, that the grid finds could be
/// closer than `linear`.
#[cfg(test)]
fn candidate_pairs(points: &[geometry::Point3], linear: f64) -> Vec<(usize, usize)> {
    let grid = Grid::new(points, linear);
    let mut pairs = Vec::new();
    for (a, &p) in points.iter().enumerate() {
        grid.visit_near(p, |b| {
            if b > a {
                pairs.push((a, b));
            }
        });
    }
    pairs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::entities::HalfEdgeSide;
    use crate::euler::tests::{plane, segment};
    use crate::{Corner, IdSource};
    use geometry::Point3;

    /// Every pair closer than `linear`, found by comparing every pair.
    fn all_close_pairs(points: &[Point3], linear: f64) -> HashSet<(usize, usize)> {
        let mut pairs = HashSet::new();
        for a in 0..points.len() {
            for b in a + 1..points.len() {
                if (points[a] - points[b]).length() < linear {
                    pairs.insert((a, b));
                }
            }
        }
        pairs
    }

    // Points spaced a little under and over the tolerance, round cell
    // boundaries and far from the origin: the candidates must include every
    // close pair.
    #[test]
    fn candidates_include_every_close_pair() {
        let linear = 1e-5;
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        for centre in [0.0, 2e-5, -1e-5, 1e3, 1e6, 4.4e10, 1e12] {
            let points: Vec<_> = (0..400)
                .map(|_| {
                    let mut c = || centre + (next() - 0.5) * 8e-5;
                    Point3::new(c(), c(), c())
                })
                .collect();
            let candidates: HashSet<_> = candidate_pairs(&points, linear).into_iter().collect();
            for pair in all_close_pairs(&points, linear) {
                assert!(candidates.contains(&pair), "{centre}: {pair:?}");
            }
        }
    }

    // A plane of vertices sharing one x used to be compared pair by pair.
    #[test]
    fn candidates_grow_with_the_vertices_not_their_square() {
        let points: Vec<_> = (0..10_000)
            .map(|i| Point3::new(0.0, f64::from(i), f64::from(i % 7) * 1000.0))
            .collect();
        assert!(candidate_pairs(&points, 1e-5).is_empty());
        let stacked: Vec<_> = (0..1000)
            .map(|i| Point3::new(0.0, 0.0, f64::from(i) * 3e-5))
            .collect();
        // Each is a candidate only with its near neighbours.
        assert!(candidate_pairs(&stacked, 1e-5).len() < 2 * stacked.len());
    }

    /// Two faces between A and B, joined along both edges, and a lone vertex C
    /// as a hole in the first. All in one shell.
    struct Parts {
        /// The cycle round the first face is `ab`, `ba`.
        ab: Handle<HalfEdge>,
        ba: Handle<HalfEdge>,
        a: Handle<Vertex>,
        c: Handle<Vertex>,
        outer: Handle<Loop>,
        hole: Handle<Loop>,
        other_loop: Handle<Loop>,
        face: Handle<Face>,
        other_face: Handle<Face>,
        shell: Handle<Shell>,
    }

    fn point(x: f64) -> Point3 {
        Point3::new(x, 0.0, 0.0)
    }

    fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
        body.halfedges.get(halfedge).unwrap().twin
    }

    fn two_faces(body: &mut Body) -> Parts {
        let outer = body.make_vertex_face_shell(point(0.0), plane()).unwrap();
        let ab = body
            .make_edge_vertex(Corner::LoneVertex(outer), point(1.0), segment())
            .unwrap();
        let (from, to) = (Corner::Before(ab), Corner::Before(twin(body, ab)));
        let made = body.make_edge_face(from, to, segment(), None).unwrap();
        let spur = body.make_edge_vertex(Corner::Before(ab), point(2.0), segment());
        let spur = spur.unwrap();
        let c = body.halfedges.get(twin(body, spur)).unwrap().origin;
        let hole = body.kill_edge_make_hole(spur).unwrap();
        let other_loop = body.halfedges.get(made).unwrap().parent_loop().unwrap();
        let face = body.loops.get(outer).unwrap().face;
        Parts {
            ab,
            ba: twin(body, made),
            a: body.halfedges.get(ab).unwrap().origin,
            c,
            outer,
            hole,
            other_loop,
            face,
            other_face: body.loops.get(other_loop).unwrap().face,
            shell: body.faces.get(face).unwrap().shell,
        }
    }

    /// The fault in a body after `damage`, having checked that it had none.
    fn fault_after(damage: impl FnOnce(&mut Body, &Parts)) -> Option<ValidationError> {
        let mut body = Body::new(IdSource::new());
        let parts = two_faces(&mut body);
        assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
        damage(&mut body, &parts);
        body.validate_structure(Tolerance::default()).err()
    }

    #[test]
    fn a_non_finite_position_is_a_fault_at_its_vertex() {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for axis in 0..3 {
                let mut vertex = None;
                let found = fault_after(|body, p| {
                    vertex = Some(p.a);
                    let at = &mut body.vertices.get_mut(p.a).unwrap().position;
                    match axis {
                        0 => at.x = value,
                        1 => at.y = value,
                        _ => at.z = value,
                    }
                });
                let entity = Entity::Vertex(vertex.unwrap());
                let expected = ValidationError {
                    fault: Fault::NonFinitePosition,
                    entity,
                };
                assert_eq!(found, Some(expected), "{value} {axis}");
            }
        }
    }

    #[test]
    fn a_huge_finite_position_is_not_a_fault() {
        let found = fault_after(|body, p| {
            body.vertices.get_mut(p.c).unwrap().position = Point3::new(1e300, -1e300, f64::MAX);
        });
        assert_eq!(found, None);
    }

    #[test]
    fn every_dangling_handle_is_found_at_its_holder() {
        type Damage = fn(&mut Body, &Parts, &Parts) -> Entity;
        fn halfedge<'a>(body: &'a mut Body, parts: &Parts) -> (&'a mut HalfEdge, Entity) {
            let halfedge = body.halfedges.get_mut(parts.ab).unwrap();
            (halfedge, Entity::HalfEdge(parts.ab))
        }
        let damages: [Damage; 14] = [
            |body, p, gone| {
                body.vertices.get_mut(p.a).unwrap().outgoing = Some(gone.ab);
                Entity::Vertex(p.a)
            },
            |body, p, gone| {
                let (h, entity) = halfedge(body, p);
                h.origin = gone.a;
                entity
            },
            |body, p, gone| {
                let (h, entity) = halfedge(body, p);
                h.twin = gone.ab;
                entity
            },
            |body, p, gone| {
                let (h, entity) = halfedge(body, p);
                h.next = gone.ab;
                entity
            },
            |body, p, gone| {
                let (h, entity) = halfedge(body, p);
                h.prev = gone.ab;
                entity
            },
            |body, p, gone| {
                let (h, entity) = halfedge(body, p);
                h.set_loop(gone.outer).unwrap();
                entity
            },
            |body, p, _| {
                let edge = body.halfedges.get(p.ab).unwrap().edge;
                body.edges.remove(edge).unwrap();
                // Both sides refer to it. The first one stored is reported.
                Entity::HalfEdge(p.ab)
            },
            |body, p, gone| {
                let edge = body.halfedges.get(p.ab).unwrap().edge;
                body.edges.get_mut(edge).unwrap().halfedge = gone.ab;
                Entity::Edge(edge)
            },
            |body, p, gone| {
                body.loops.get_mut(p.outer).unwrap().face = gone.face;
                Entity::Loop(p.outer)
            },
            |body, p, gone| {
                body.loops.get_mut(p.outer).unwrap().boundary = LoopBoundary::HalfEdges(gone.ab);
                Entity::Loop(p.outer)
            },
            |body, p, gone| {
                body.loops.get_mut(p.hole).unwrap().boundary = LoopBoundary::Vertex(gone.c);
                Entity::Loop(p.hole)
            },
            |body, p, gone| {
                body.faces.get_mut(p.face).unwrap().shell = gone.shell;
                Entity::Face(p.face)
            },
            |body, p, gone| {
                body.faces.get_mut(p.face).unwrap().inner.push(gone.hole);
                Entity::Face(p.face)
            },
            |body, p, gone| {
                body.shells.get_mut(p.shell).unwrap().faces.push(gone.face);
                Entity::Shell(p.shell)
            },
        ];
        for (i, damage) in damages.into_iter().enumerate() {
            let mut entity = None;
            let error = fault_after(|body, parts| {
                // A second copy, all of whose handles are then stale.
                let gone = two_faces(body);
                let halfedges: Vec<_> = body.halfedges.iter().map(|(h, _)| h).collect();
                for h in &halfedges[4..] {
                    let edge = body.halfedges.remove(*h).unwrap().edge;
                    // Removed along with the first of its halfedges.
                    let _ = body.edges.remove(edge);
                }
                let vertices: Vec<_> = body.vertices.iter().map(|(h, _)| h).collect();
                for v in &vertices[3..] {
                    body.vertices.remove(*v).unwrap();
                }
                for l in [gone.outer, gone.hole, gone.other_loop] {
                    body.loops.remove(l).unwrap();
                }
                for f in [gone.face, gone.other_face] {
                    body.faces.remove(f).unwrap();
                }
                body.shells.remove(gone.shell).unwrap();
                assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
                entity = Some(damage(body, parts, &gone));
            });
            let error = error.unwrap();
            assert_eq!(error.fault, Fault::DanglingHandle, "{i}");
            assert_eq!(Some(error.entity), entity, "{i}");
        }
    }

    #[test]
    fn links_that_disagree_are_found() {
        type Damage = fn(&mut Body, &Parts);
        let damages: [(Fault, Damage); 21] = [
            (Fault::OwnerMismatch, |body, p| {
                body.shells.get_mut(p.shell).unwrap().faces.push(p.face);
            }),
            (Fault::OwnerMismatch, |body, p| {
                body.shells.get_mut(p.shell).unwrap().faces.pop();
            }),
            (Fault::OwnerMismatch, |body, p| {
                let faces = Vec::new();
                let empty = body.shells.insert(Shell { faces }).unwrap();
                body.faces.get_mut(p.face).unwrap().shell = empty;
            }),
            (Fault::OwnerMismatch, |body, p| {
                body.faces.get_mut(p.face).unwrap().inner.push(p.hole);
            }),
            (Fault::OwnerMismatch, |body, p| {
                body.faces.get_mut(p.face).unwrap().inner.clear();
            }),
            (Fault::OwnerMismatch, |body, p| {
                body.loops.get_mut(p.hole).unwrap().face = p.other_face;
            }),
            // Never gets back to where it started.
            (Fault::LoopNotClosed, |body, p| {
                body.halfedges.get_mut(p.ba).unwrap().next = p.ba;
            }),
            // Skips a halfedge.
            (Fault::LoopNotClosed, |body, p| {
                body.halfedges.get_mut(p.ab).unwrap().next = p.ab;
            }),
            (Fault::LoopNotClosed, |body, p| {
                body.halfedges.get_mut(p.ab).unwrap().prev = p.ab;
            }),
            (Fault::LoopNotClosed, |body, p| {
                let halfedge = body.halfedges.get_mut(p.ab).unwrap();
                halfedge.set_loop(p.other_loop).unwrap();
            }),
            (Fault::TwinNotReciprocal, |body, p| {
                body.halfedges.get_mut(p.ab).unwrap().twin = p.ba;
            }),
            (Fault::TwinNotReciprocal, |body, p| {
                body.halfedges.get_mut(p.ab).unwrap().twin = p.ab;
            }),
            (Fault::EdgeMismatch, |body, p| {
                let other = body.halfedges.get(p.ba).unwrap().edge;
                body.halfedges.get_mut(p.ab).unwrap().edge = other;
            }),
            // Both pairs of twins on one edge, and nothing on the other.
            (Fault::EdgeMismatch, |body, p| {
                let other = body.halfedges.get(p.ba).unwrap().edge;
                for side in [p.ab, twin(body, p.ab)] {
                    body.halfedges.get_mut(side).unwrap().edge = other;
                }
            }),
            // The same, with the other edge gone.
            (Fault::EdgeMismatch, |body, p| {
                let other = body.halfedges.get(p.ba).unwrap().edge;
                let edge = body.halfedges.get(p.ab).unwrap().edge;
                for side in [p.ab, twin(body, p.ab)] {
                    body.halfedges.get_mut(side).unwrap().edge = other;
                }
                body.edges.remove(edge).unwrap();
            }),
            // Only the side that its edge does not name.
            (Fault::EdgeMismatch, |body, p| {
                let other = body.halfedges.get(p.ba).unwrap().edge;
                let side = twin(body, p.ab);
                body.halfedges.get_mut(side).unwrap().edge = other;
            }),
            // An edge that no halfedge refers to.
            (Fault::EdgeMismatch, |body, p| {
                let (halfedge, curve) = (p.ab, segment().curve);
                body.edges
                    .insert(Edge {
                        halfedge,
                        curve,
                        tolerance: None,
                    })
                    .unwrap();
            }),
            (Fault::VertexMismatch, |body, p| {
                body.vertices.get_mut(p.a).unwrap().outgoing = Some(p.ba);
            }),
            (Fault::VertexMismatch, |body, p| {
                body.vertices.get_mut(p.a).unwrap().outgoing = None;
            }),
            (Fault::VertexMismatch, |body, p| {
                body.vertices.get_mut(p.c).unwrap().outgoing = Some(p.ab);
            }),
            // A vertex that nothing refers to.
            (Fault::VertexMismatch, |body, _| {
                let (position, outgoing) = (point(9.0), None);
                let vertex = Vertex {
                    position,
                    outgoing,
                    tolerance: None,
                };
                body.vertices.insert(vertex).unwrap();
            }),
        ];
        for (i, (fault, damage)) in damages.into_iter().enumerate() {
            let found = fault_after(damage).map(|error| error.fault);
            assert_eq!(found, Some(fault), "{i}");
        }
    }

    // One vertex bounding two loops, and one that both has edges and bounds a
    // loop alone.
    #[test]
    fn lone_vertex_bounds_one_loop_and_has_no_edges() {
        for shared_with_edges in [true, false] {
            let error = fault_after(|body, p| {
                let face = p.other_face;
                let vertex = if shared_with_edges { p.a } else { p.c };
                let boundary = LoopBoundary::Vertex(vertex);
                let extra = body.loops.insert(Loop { face, boundary }).unwrap();
                body.faces.get_mut(face).unwrap().inner.push(extra);
                if shared_with_edges {
                    body.vertices.get_mut(vertex).unwrap().outgoing = None;
                }
            });
            assert_eq!(error.unwrap().fault, Fault::VertexMismatch);
        }
    }

    // Turns one face over: its loop runs the other way round, so each of its
    // edges is used twice in the same direction.
    #[test]
    fn face_wound_against_its_neighbours_is_found() {
        let error = fault_after(|body, p| {
            let a = body.halfedges.get(p.ab).unwrap().origin;
            let b = body.halfedges.get(p.ba).unwrap().origin;
            body.halfedges.get_mut(p.ab).unwrap().origin = b;
            body.halfedges.get_mut(p.ba).unwrap().origin = a;
            for (vertex, outgoing) in [(a, p.ba), (b, p.ab)] {
                body.vertices.get_mut(vertex).unwrap().outgoing = Some(outgoing);
            }
        });
        assert_eq!(error.unwrap().fault, Fault::InconsistentWinding);
    }

    /// Moves every face of `from` into `into`.
    fn merge_shells(body: &mut Body, into: Handle<Shell>, from: Handle<Shell>) {
        for face in body.shells.remove(from).unwrap().faces {
            body.faces.get_mut(face).unwrap().shell = into;
            body.shells.get_mut(into).unwrap().faces.push(face);
        }
    }

    /// Makes the halfedges of `from` start at `into`, so that the two are one.
    fn merge_vertices(body: &mut Body, into: Handle<Vertex>, from: Handle<Vertex>) {
        let all: Vec<_> = body.halfedges.iter().map(|(h, _)| h).collect();
        for halfedge in all {
            let halfedge = body.halfedges.get_mut(halfedge).unwrap();
            if halfedge.origin == from {
                halfedge.origin = into;
            }
        }
        body.vertices.remove(from).unwrap();
    }

    // Each body passes every check of single links.
    #[test]
    fn two_closed_surfaces_in_one_shell_break_the_formula() {
        let error = fault_after(|body, p| {
            let other = two_faces(body);
            merge_shells(body, p.shell, other.shell);
        });
        assert_eq!(error.unwrap().fault, Fault::EulerPoincare);
    }

    // Pinching a surface at one vertex leaves the count odd. At two, it equals
    // that of a torus, so only the fans give it away.
    #[test]
    fn pinched_vertices_are_found() {
        for (pinches, fault) in [(1, Fault::EulerPoincare), (2, Fault::NonManifoldVertex)] {
            let error = fault_after(|body, p| {
                for i in 0..pinches {
                    let spur = body
                        .make_edge_vertex(Corner::Before(p.ab), point(f64::from(3 + i)), segment())
                        .unwrap();
                    let end = body.halfedges.get(twin(body, spur)).unwrap().origin;
                    let b = body.halfedges.get(p.ba).unwrap().origin;
                    merge_vertices(body, b, end);
                }
            });
            assert_eq!(error.unwrap().fault, fault, "{pinches}");
        }
    }

    /// One vertex, two closed edges and one face, whose loop uses each edge
    /// once in each direction.
    fn torus(body: &mut Body, at: Point3) -> Handle<Shell> {
        let outer = body.make_vertex_face_shell(at, plane()).unwrap();
        let corner = Corner::LoneVertex(outer);
        let first = body.make_edge_face(corner, corner, segment(), None);
        let first = first.unwrap();
        let first_back = twin(body, first);
        let corner = Corner::Before(first_back);
        let second = body.make_edge_face(corner, corner, segment(), None);
        let second = second.unwrap();
        for side in [first, second] {
            let bound = body.halfedges.get(side).unwrap().parent_loop().unwrap();
            let face = body.loops.remove(bound).unwrap().face;
            let shell = body.faces.remove(face).unwrap().shell;
            body.shells
                .get_mut(shell)
                .unwrap()
                .faces
                .retain(|&f| f != face);
        }
        let cycle = [first, second, first_back, twin(body, second)];
        for (i, &halfedge) in cycle.iter().enumerate() {
            let halfedge = body.halfedges.get_mut(halfedge).unwrap();
            halfedge.set_loop(outer).unwrap();
            halfedge.next = cycle[(i + 1) % 4];
            halfedge.prev = cycle[(i + 3) % 4];
        }
        let face = body.loops.get(outer).unwrap().face;
        body.faces.get(face).unwrap().shell
    }

    #[test]
    fn shell_with_a_handle_is_valid() {
        let mut body = Body::new(IdSource::new());
        torus(&mut body, point(0.0));
        assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
    }

    // All of them satisfy the formula.
    #[test]
    fn shell_must_be_one_connected_surface() {
        let disconnected = Fault::ShellNotConnected;
        // A torus adds nothing to the count, so with it the sphere still
        // counts as one sphere.
        let error = fault_after(|body, p| {
            let other = torus(body, point(5.0));
            merge_shells(body, p.shell, other);
        });
        assert_eq!(error.unwrap().fault, disconnected);
        // Two faces that share edges, in different shells.
        let error = fault_after(|body, p| {
            let faces = vec![p.other_face];
            let other = body.shells.insert(Shell { faces }).unwrap();
            body.faces.get_mut(p.other_face).unwrap().shell = other;
            body.shells.get_mut(p.shell).unwrap().faces.pop();
        });
        assert_eq!(error.unwrap().fault, disconnected);
        // The same, with a torus in each making up the number of faces.
        let error = fault_after(|body, p| {
            let faces = vec![p.other_face];
            let other = body.shells.insert(Shell { faces }).unwrap();
            body.faces.get_mut(p.other_face).unwrap().shell = other;
            body.shells.get_mut(p.shell).unwrap().faces.pop();
            for (shell, x) in [(p.shell, 5.0), (other, 6.0)] {
                let torus = torus(body, point(x));
                merge_shells(body, shell, torus);
            }
        });
        assert_eq!(error.unwrap().fault, disconnected);
        let error = fault_after(|body, _| {
            body.shells.insert(Shell { faces: Vec::new() }).unwrap();
        });
        assert_eq!(error.unwrap().fault, disconnected);
    }

    /// The shell of the face whose outer loop is `outer`.
    fn shell_of(body: &Body, outer: Handle<Loop>) -> Handle<Shell> {
        let face = body.loops.get(outer).unwrap().face;
        body.faces.get(face).unwrap().shell
    }

    // Two single-vertex faces in one shell: V = 2, E = 0, F = 2, L = 2, so
    // X = V - E + F - (L - F) = 4 and gained exceeds lost by 4. This is the
    // smallest body with X above 2, and it is rejected by the first conjunct.
    #[test]
    fn negative_genus_is_rejected() {
        let mut body = Body::new(IdSource::new());
        let first = body.make_vertex_face_shell(point(0.0), plane()).unwrap();
        let second = body.make_vertex_face_shell(point(1.0), plane()).unwrap();
        assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
        let (into, from) = (shell_of(&body, first), shell_of(&body, second));
        merge_shells(&mut body, into, from);
        let error = body.validate_structure(Tolerance::default()).unwrap_err();
        assert_eq!(error.fault, Fault::EulerPoincare);
        assert_eq!(error.entity, Entity::Shell(into));
    }

    // Identifying the two vertices of the two-faces body gives V = 2, E = 2,
    // F = 2, L = 3, so X = 1. Gained is 12 and lost 14: lost - gained = 2 is
    // not a multiple of 4, so only the parity condition fails.
    #[test]
    fn odd_parity_is_rejected() {
        let error = fault_after(|body, p| {
            let b = body.halfedges.get(p.ba).unwrap().origin;
            assert_ne!(b, p.a);
            merge_vertices(body, p.a, b);
        });
        let error = error.unwrap();
        assert_eq!(error.fault, Fault::EulerPoincare);
        assert!(matches!(error.entity, Entity::Shell(_)));
    }

    /// One vertex, four closed edges and one face, whose loop runs
    /// `a b a' b' c d c' d'`: the octagon that makes a surface of genus two.
    /// Its counts are V = 1, E = 4, F = 1, L = 1, so X = -2.
    fn genus_two(body: &mut Body, at: Point3) -> Handle<Shell> {
        let outer = body.make_vertex_face_shell(at, plane()).unwrap();
        let (mut forward, mut backward) = (Vec::new(), Vec::new());
        let mut corner = Corner::LoneVertex(outer);
        for _ in 0..4 {
            let out = body
                .make_edge_face(corner, corner, segment(), None)
                .unwrap();
            let back = twin(body, out);
            corner = Corner::Before(back);
            forward.push(out);
            backward.push(back);
        }
        // Each closed edge came with a face of its own, which is not wanted.
        for &out in &forward {
            let bound = body.halfedges.get(out).unwrap().parent_loop().unwrap();
            let face = body.loops.remove(bound).unwrap().face;
            let shell = body.faces.remove(face).unwrap().shell;
            body.shells
                .get_mut(shell)
                .unwrap()
                .faces
                .retain(|&f| f != face);
        }
        let cycle = [
            forward[0],
            forward[1],
            backward[0],
            backward[1],
            forward[2],
            forward[3],
            backward[2],
            backward[3],
        ];
        for (i, &halfedge) in cycle.iter().enumerate() {
            let halfedge = body.halfedges.get_mut(halfedge).unwrap();
            halfedge.set_loop(outer).unwrap();
            halfedge.next = cycle[(i + 1) % 8];
            halfedge.prev = cycle[(i + 7) % 8];
        }
        shell_of(body, outer)
    }

    // The genus-two count, X = -2: gained is 6 and lost 14, so lost - gained
    // is 8, a whole number of handles (two).
    #[test]
    fn shell_of_genus_two_is_valid() {
        let mut body = Body::new(IdSource::new());
        genus_two(&mut body, point(0.0));
        assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
    }

    fn free(body: &mut Body, halfedge: Handle<HalfEdge>) {
        body.halfedges.get_mut(halfedge).unwrap().side = HalfEdgeSide::Free;
    }

    /// Removes the second face and its loop, but none of its halfedges.
    fn remove_other_face(body: &mut Body, p: &Parts) {
        body.loops.remove(p.other_loop).unwrap();
        body.faces.remove(p.other_face).unwrap();
        let shell = body.shells.get_mut(p.shell).unwrap();
        shell.faces.retain(|&face| face != p.other_face);
    }

    #[test]
    fn a_free_halfedge_in_a_loop_is_found() {
        let mut entity = None;
        let found = fault_after(|body, p| {
            free(body, p.ab);
            entity = Some(Entity::HalfEdge(p.ab));
        });
        let found = found.unwrap();
        assert_eq!(found.fault, Fault::LoopNotClosed);
        assert_eq!(Some(found.entity), entity);
    }

    // One face whose whole outer boundary is open. It is a sound disc with a
    // lone vertex in it: V = 3, E = 2, F = 1, L = 2 and one boundary cycle, so
    // twice the formula has 12 on each side.
    #[test]
    fn a_cycle_of_free_halfedges_is_accepted() {
        let found = fault_after(|body, p| {
            for side in [p.ab, p.ba] {
                let side = twin(body, side);
                free(body, side);
            }
            remove_other_face(body, p);
        });
        assert_eq!(found, None);
    }

    #[test]
    fn faces_are_not_connected_across_a_free_halfedge() {
        let mut body = Body::new(IdSource::new());
        let p = two_faces(&mut body);
        assert_eq!(body.check_shells_connected(), Ok(()));
        // The faces still meet across the other edge.
        let side = twin(&body, p.ab);
        free(&mut body, side);
        assert_eq!(body.check_shells_connected(), Ok(()));
        let side = twin(&body, p.ba);
        free(&mut body, side);
        let apart = ValidationError {
            fault: Fault::ShellNotConnected,
            entity: Entity::Shell(p.shell),
        };
        assert_eq!(body.check_shells_connected(), Err(apart));
        remove_other_face(&mut body, &p);
        assert_eq!(body.check_shells_connected(), Ok(()));
    }

    #[test]
    fn the_winding_of_a_loop_with_a_free_halfedge_is_a_fault() {
        let mut body = Body::new(IdSource::new());
        let p = two_faces(&mut body);
        free(&mut body, p.ab);
        let expected = ValidationError {
            fault: Fault::LoopNotClosed,
            entity: Entity::HalfEdge(p.ab),
        };
        assert_eq!(body.winding(p.outer), Err(expected));
    }
}
