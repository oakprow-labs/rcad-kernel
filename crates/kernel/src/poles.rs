//! The poles of a turn: where a spline side, a cone or a sphere reaches the axis, so that
//! its circle there is one point. The side keeps its rectangle in (u, v), with a marker for the
//! side of it that is the pole.

use crate::layered::{LayeredBody, LayeredError, LayeredRole, face_of};
use crate::moved_profile::Segment;
use crate::on_axis::{END_EDGE, SIDE, START_EDGE, START_VERTEX, UPRIGHT, edges, made, named};
use crate::report::{EntityRef, Kind, Report};
use geometry::Point3;
use topology::{
    Body, CollapsedSideMarker, Corner, EdgeGeometry, HalfEdge, Handle, IdSource, TopologyError,
};

/// One end of an edge of the profile, on the axis.
pub(crate) struct Pole<'a> {
    /// The edge, and what it sweeps.
    pub segment: usize,
    pub side: &'a Segment,
    /// Whether it is where the edge starts.
    pub at_start: bool,
    /// The corner of the profile there, and the one at the edge's other end.
    pub corner: usize,
    pub other: usize,
    pub position: Point3,
}

impl Pole<'_> {
    fn seam(&self) -> EdgeGeometry {
        self.side.seam()
    }

    /// Marks the pole on the side's face, where `halfedge` starts to run along the
    /// seam, and names the two.
    fn mark(
        &self,
        body: &mut Body,
        report: &mut Report<LayeredRole>,
        halfedge: Handle<HalfEdge>,
    ) -> Result<(), TopologyError> {
        // The loop goes round the rectangle anticlockwise, so along its start it runs
        // with the circles and along its end against them.
        let path = &self.side.uprights[usize::from(!self.at_start)];
        let marker = CollapsedSideMarker::new(path.clone(), !self.at_start);
        body.set_collapsed_side(halfedge, marker)?;
        let halfedge = body.halfedges().get(halfedge)?;
        let vertex = EntityRef::vertex(body.vertices().id(halfedge.origin())?);
        let seam = EntityRef::edge(body.edges().id(halfedge.edge())?);
        report.set(vertex, made(START_VERTEX, self.corner));
        report.set(seam, made(START_EDGE, self.segment));
        Ok(())
    }
}

/// Runs the first and the last side of a full turn on to their poles. Before that each
/// is a cap of the stack, with its circle for its only edge.
pub(crate) fn add_poles(
    built: LayeredBody,
    poles: &[Pole<'_>],
) -> Result<LayeredBody, LayeredError> {
    let (mut body, mut report) = built.into_parts();
    for (corner, id) in edges(&report, UPRIGHT) {
        for pole in poles.iter().filter(|pole| pole.other == corner) {
            let circle = body.edges().get(body.edges().handle(id)?)?.halfedge();
            let from_pole = if pole.at_start {
                let circle = body.halfedges().get(circle)?.twin();
                make_edge_from_vertex(&mut body, circle, pole)?
            } else {
                let to_pole = Corner::Before(circle);
                let to_pole = body.make_edge_vertex(to_pole, pole.position, pole.seam())?;
                body.halfedges().get(to_pole)?.twin()
            };
            pole.mark(&mut body, &mut report, from_pole)?;
        }
    }
    Ok(LayeredBody::from_parts(body, report))
}

/// Makes the seam from a pole that is not there yet to the start of `circle`. An edge
/// is made from a vertex that is there, so one the other way holds the pole until the
/// circle is a hole beside it.
fn make_edge_from_vertex(
    body: &mut Body,
    circle: Handle<HalfEdge>,
    pole: &Pole<'_>,
) -> Result<Handle<HalfEdge>, TopologyError> {
    let hold = body.make_edge_vertex(Corner::Before(circle), pole.position, pole.seam())?;
    let hold = body.halfedges().get(hold)?;
    let (back, lone) = (hold.twin(), hold.parent_loop());
    let lone = lone.ok_or(TopologyError::FreeHalfEdge)?;
    body.kill_edge_make_hole(back)?;
    let from = Corner::LoneVertex(lone);
    body.make_edge_kill_hole(from, Corner::Before(circle), pole.seam())
}

/// Marks the poles of a part turn, once its caps share the vertex of each.
pub(crate) fn add_part_poles(
    built: LayeredBody,
    poles: &[Pole<'_>],
) -> Result<LayeredBody, LayeredError> {
    let (mut body, report) = built.into_parts();
    for pole in poles {
        // The side's loop runs along the start's edge from the edge's start, and
        // along the end's edge from its end.
        let role = if pole.at_start { START_EDGE } else { END_EDGE };
        let side = named(&report, Kind::Face, SIDE, pole.segment)?;
        let side = body.faces().handle(side)?;
        let edge = named(&report, Kind::Edge, role, pole.segment)?;
        let mut halfedge = body.edges().get(body.edges().handle(edge)?)?.halfedge();
        if face_of(&body, halfedge)? != side {
            halfedge = body.halfedges().get(halfedge)?.twin();
        }
        let path = &pole.side.uprights[usize::from(!pole.at_start)];
        let marker = CollapsedSideMarker::new(path.clone(), pole.at_start);
        body.set_collapsed_side(halfedge, marker)?;
    }
    Ok(LayeredBody::from_parts(body, report))
}

/// Builds the solid whose only side goes from one pole to the other. Its only edge is
/// the seam.
pub(crate) fn build_between_poles(
    start: &Pole<'_>,
    end: &Pole<'_>,
    ids: IdSource,
) -> Result<LayeredBody, LayeredError> {
    let (mut body, mut report) = (Body::new(ids), Report::new());
    let side = start.side.side.turned_over();
    let lone = body.make_vertex_face_shell(start.position, side.surface)?;
    let up = body.make_edge_vertex(Corner::LoneVertex(lone), end.position, start.seam())?;
    let down = body.halfedges().get(up)?.twin();
    let face = face_of(&body, up)?;
    body.set_face_sense(face, side.same_sense)?;
    let face = EntityRef::face(body.faces().id(face)?);
    report.set(face, made(SIDE, start.segment));
    start.mark(&mut body, &mut report, up)?;
    end.mark(&mut body, &mut report, down)?;
    Ok(LayeredBody::from_parts(body, report))
}
