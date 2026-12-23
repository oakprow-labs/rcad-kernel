//! Cutting an edge in two along its length (P5-7), the inverse of sewing.
//!
//! Like [`sew_edges`](Body::sew_edges) it is not one of design.md's classic
//! operators, keeps the Euler-Poincaré formula with the boundary count `B`,
//! checks structure only, and either succeeds or leaves the body as it was.

use crate::entities::HalfEdgeSide;
use crate::split::Made;
use crate::{Body, Edge, Face, HalfEdge, Handle, LoopBoundary, Shell, TopologyError, Vertex};
use std::collections::HashSet;

/// A shell and the faces that leave it.
type Parted = Option<(Handle<Shell>, Vec<Handle<Face>>)>;

/// The free halfedge that starts a chain once the edge is cut.
#[derive(Clone, Copy)]
enum Lead {
    /// The free halfedge already there, the chain's first member.
    Old,
    /// The new twin of the halfedge across from `keep`.
    AfterKeep,
    /// The new twin of `keep`.
    AfterAcross,
}

/// The halfedges starting at one vertex that stay together once the edge is
/// cut: a stretch of its fan from one free halfedge to the halfedge before
/// the next, whose twin is free.
struct Chain {
    vertex: Handle<Vertex>,
    lead: Lead,
    members: Vec<Handle<HalfEdge>>,
    kept: bool,
}

impl Body {
    /// Cuts the edge of `keep` in two along its length, the inverse of
    /// [`sew_edges`](Self::sew_edges): the halfedge across from `keep` moves
    /// to a new edge, and each of the two edges gets a new free halfedge as
    /// its twin. Returns the new edge's free halfedge, which runs the way
    /// `keep` does; passing it to `sew_edges` as `gone`, with `keep`'s new
    /// twin as `keep` and `keep`'s two vertices as survivors, end first, and
    /// no p-curve, sews the edge again.
    ///
    /// `keep`'s edge keeps its handle, ID, curve and tolerance, and the new
    /// edge shares the curve and copies the tolerance. Each edge's own
    /// halfedge is on the side it was and runs the way it did: the edge whose
    /// own halfedge was across from `keep` now has `keep`'s new twin as its
    /// own, and the new edge has the halfedge across. No p-curve and no
    /// collapsed-side marker changes, so the cut takes no geometry.
    ///
    /// A vertex splits only where the cut leaves its halfedges in more than
    /// one part, each new vertex copying its position and stored tolerance:
    /// an end of an open edge with faces all round it stays one vertex, an
    /// end on a boundary splits in two, and the vertex of a closed edge
    /// splits in two, or three on a boundary. The part with `keep`'s start
    /// keeps the vertex there, and so does the part with `keep`'s end, if the
    /// edge was open. If the edge was the only one joining two parts of its
    /// shell, the part with `keep`'s face keeps the shell, and the other part
    /// moves to a new shell, its faces in the order they had.
    ///
    /// The checks run in this order, and each runs before any change:
    ///
    /// 1. [`TopologyError::StaleHandle`] if `keep` is not in this body;
    /// 2. [`TopologyError::FreeHalfEdge`] if `keep` is free;
    /// 3. [`TopologyError::EdgeWouldBeWire`] if the halfedge across from it
    ///    is free, which would leave the new edge with no face;
    /// 4. [`TopologyError::ArenaFull`] or [`TopologyError::IdsExhausted`] if
    ///    the edge, its two halfedges and any new vertices and shell cannot
    ///    all be made (at most six IDs; those used before the failure are not
    ///    given back).
    pub fn cut_edge(&mut self, keep: Handle<HalfEdge>) -> Result<Handle<HalfEdge>, TopologyError> {
        let kept = self.halfedges.get(keep)?;
        kept.require_loop()?;
        let (across, edge) = (kept.twin, kept.edge);
        let start = kept.origin;
        let other = self.halfedges.get(across)?;
        if other.parent_loop().is_none() {
            return Err(TopologyError::EdgeWouldBeWire);
        }
        let finish = other.origin;

        let mut chains = self.chains(keep, across, start)?;
        if finish != start {
            chains.extend(self.chains(keep, across, finish)?);
        }
        let parted = self.parted_faces(keep, across)?;
        let old = self.edges.get(edge)?;
        let (curve, tolerance, own) = (old.curve.clone(), old.tolerance, old.halfedge);

        let mut made = Made::default();
        let parts = (|| {
            let stand_in = |origin| HalfEdge {
                origin,
                twin: keep,
                next: keep,
                prev: keep,
                edge,
                side: HalfEdgeSide::Free,
            };
            let k = self.halfedges.insert(stand_in(finish))?;
            made.halfedges.push(k);
            let g = self.halfedges.insert(stand_in(start))?;
            made.halfedges.push(g);
            let new_edge = self.edges.insert(Edge {
                halfedge: if own == across { across } else { g },
                curve,
                tolerance,
            })?;
            made.edges.push(new_edge);
            let mut vertices = Vec::with_capacity(chains.len());
            for chain in &chains {
                if chain.kept {
                    vertices.push(chain.vertex);
                    continue;
                }
                let from = self.vertices.get(chain.vertex)?;
                let split = self.vertices.insert(Vertex {
                    position: from.position,
                    outgoing: None,
                    tolerance: from.tolerance,
                })?;
                made.vertices.push(split);
                vertices.push(split);
            }
            let shell = match &parted {
                Some((_, faces)) => {
                    let faces = faces.clone();
                    let shell = self.shells.insert(Shell { faces })?;
                    made.shells.push(shell);
                    Some(shell)
                }
                None => None,
            };
            Ok((k, g, new_edge, vertices, shell))
        })();
        let (k, g, new_edge, vertices, shell) = match parts {
            Ok(parts) => parts,
            Err(error) => {
                self.unmake(made)?;
                return Err(error);
            }
        };

        self.halfedges.get_mut(keep)?.twin = k;
        let moved = self.halfedges.get_mut(across)?;
        moved.twin = g;
        moved.edge = new_edge;
        let new_free = self.halfedges.get_mut(g)?;
        new_free.twin = across;
        new_free.edge = new_edge;
        if own == across {
            self.edges.get_mut(edge)?.halfedge = k;
        }
        for (chain, vertex) in chains.into_iter().zip(vertices) {
            let lead = match chain.lead {
                Lead::Old => *chain.members.first().ok_or(TopologyError::StaleHandle)?,
                Lead::AfterKeep => g,
                Lead::AfterAcross => k,
            };
            let last = *chain.members.last().ok_or(TopologyError::StaleHandle)?;
            let ends_here = match last {
                h if h == keep => k,
                h if h == across => g,
                h => self.halfedges.get(h)?.twin,
            };
            self.link(ends_here, lead)?;
            self.halfedges.get_mut(lead)?.origin = vertex;
            for &member in &chain.members {
                self.halfedges.get_mut(member)?.origin = vertex;
            }
            let at = self.vertices.get_mut(vertex)?;
            if at.outgoing.is_none_or(|h| !chain.members.contains(&h)) {
                at.outgoing = Some(lead);
            }
        }
        if let (Some((old_shell, faces)), Some(shell)) = (parted, shell) {
            for &face in &faces {
                self.faces.get_mut(face)?.shell = shell;
            }
            let gone: HashSet<_> = faces.into_iter().collect();
            self.shells
                .get_mut(old_shell)?
                .faces
                .retain(|f| !gone.contains(f));
        }
        Ok(g)
    }

    /// The chains at `vertex` once the edge of `keep` and `across` is cut,
    /// worked out from its fan as it is. The fan breaks after `keep`, after
    /// `across`, and after each halfedge whose twin is already free.
    fn chains(
        &self,
        keep: Handle<HalfEdge>,
        across: Handle<HalfEdge>,
        vertex: Handle<Vertex>,
    ) -> Result<Vec<Chain>, TopologyError> {
        let fan = self.fan(vertex)?;
        let mut breaks = Vec::with_capacity(fan.len());
        for &h in &fan {
            let twin = self.halfedges.get(h)?.twin;
            let free = self.halfedges.get(twin)?.parent_loop().is_none();
            breaks.push(h == keep || h == across || free);
        }
        // A valid fan at an end of the edge holds `keep` or `across`.
        let first = breaks
            .iter()
            .position(|&b| b)
            .ok_or(TopologyError::StaleHandle)?;
        let lead_after = |h| match h {
            h if h == keep => Lead::AfterKeep,
            h if h == across => Lead::AfterAcross,
            _ => Lead::Old,
        };
        let mut chains = Vec::new();
        let mut lead = lead_after(fan[first]);
        let mut members = Vec::new();
        for i in 1..=fan.len() {
            let at = (first + i) % fan.len();
            members.push(fan[at]);
            if breaks[at] {
                chains.push(Chain {
                    vertex,
                    lead,
                    members: std::mem::take(&mut members),
                    kept: false,
                });
                lead = lead_after(fan[at]);
            }
        }
        // The chain ending with `keep` keeps `keep`'s start; at its end, the
        // chain led by `keep`'s new twin, which starts with the halfedge
        // after `keep`.
        let starts_here = self.halfedges.get(keep)?.origin == vertex;
        for chain in &mut chains {
            chain.kept = if starts_here {
                chain.members.last() == Some(&keep)
            } else {
                matches!(chain.lead, Lead::AfterAcross)
            };
        }
        Ok(chains)
    }

    /// If the faces of `keep` and `across` fall into two parts of their
    /// shell once the edge between them is cut, the shell and the faces of
    /// the part without `keep`'s face, in the shell's order.
    fn parted_faces(
        &self,
        keep: Handle<HalfEdge>,
        across: Handle<HalfEdge>,
    ) -> Result<Parted, TopologyError> {
        let face_of = |h| -> Result<Handle<Face>, TopologyError> {
            let parent_loop = self.halfedges.get(h)?.require_loop()?;
            Ok(self.loops.get(parent_loop)?.face)
        };
        let (mine, theirs) = (face_of(keep)?, face_of(across)?);
        let mut reached = HashSet::from([mine]);
        let mut todo = vec![mine];
        while let Some(face) = todo.pop() {
            if face == theirs {
                return Ok(None);
            }
            let data = self.faces.get(face)?;
            for bound in std::iter::once(data.outer).chain(data.inner.iter().copied()) {
                let LoopBoundary::HalfEdges(first) = self.loops.get(bound)?.boundary else {
                    continue;
                };
                for h in self.next_cycle(first)? {
                    if h == keep || h == across {
                        continue;
                    }
                    let twin = self.halfedges.get(self.halfedges.get(h)?.twin)?;
                    let Some(next_loop) = twin.parent_loop() else {
                        continue;
                    };
                    let next_face = self.loops.get(next_loop)?.face;
                    if reached.insert(next_face) {
                        todo.push(next_face);
                    }
                }
            }
        }
        let shell = self.faces.get(mine)?.shell;
        let faces = self.shells.get(shell)?.faces.iter().copied();
        let rest = faces.filter(|f| !reached.contains(f)).collect();
        Ok(Some((shell, rest)))
    }
}
