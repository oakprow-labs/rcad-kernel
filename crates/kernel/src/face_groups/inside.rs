//! A point of a face that is well inside it.

use super::FaceGroupError;
use crate::locate::{Region, boundary_of, foot_on, widened};
use crate::{BooleanFault, EntityRef, LocateError};
use geometry::{Curve, Cylinder, Plane, Point2, Point3, Surface};
use numeric::Tolerance;
use topology::{Body, Face, Handle};

/// How far from an edge or a vertex a point well inside a face is at least
/// (`>=`), in tolerances, or in those that the edge or the vertex stores if they
/// are larger.
///
/// The other body comes through the face at its arcs. This far from one, a sheet
/// that crosses the face at 4 degrees or more is over the tolerance away, so the
/// point is not on the other body because of it. A strip needs twice this to have
/// such a point, which is well below the 100 tolerances that features are apart.
const WELL_INSIDE: f64 = 16.0;

/// How many places of a face are looked at, at most, if none is well inside.
const MOST: usize = 4096;

/// How many are looked at, at most, for a better one than that found.
const ENOUGH: usize = 256;

/// A rectangle in (u, v), as its middle and half its sides.
#[derive(Clone, Copy)]
struct Cell {
    middle: Point2,
    half: [f64; 2],
}

/// A face on a plane or a cylinder, with what bounds it.
pub(super) struct Outline<'a> {
    pub(super) face: Handle<Face>,
    surface: &'a (dyn Surface + Send + Sync),
    /// How far a step in `u` and one in `v` move in space per unit.
    speeds: [f64; 2],
    region: Region,
    whole: Cell,
    /// The edges and the vertices, each with its tolerance.
    edges: Vec<(&'a (dyn Curve + Send + Sync), f64)>,
    vertices: Vec<(Point3, f64)>,
    /// The straight stretches that are kept off.
    stretches: Vec<([Point3; 2], f64)>,
    tolerance: Tolerance,
}

impl<'a> Outline<'a> {
    pub(super) fn of(
        body: &'a Body,
        face: Handle<Face>,
        tolerance: Tolerance,
    ) -> Result<Self, FaceGroupError> {
        let surface = body.faces().get(face)?.surface();
        let any = surface.as_any();
        let speeds = if any.is::<Plane>() {
            [1.0, 1.0]
        } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
            [cylinder.radius(), 1.0]
        } else {
            let face = EntityRef::face(body.faces().id(face)?);
            let fault = BooleanFault::UnsupportedSurface { face };
            return Err(FaceGroupError::Fault(fault));
        };
        let boundary = boundary_of(body, face)?;
        let mut corners = boundary.lone;
        let mut edges = Vec::new();
        for &halfedge in &boundary.halfedges {
            let halfedge = body.halfedges().get(halfedge)?;
            corners.push(halfedge.origin());
            let edge = body.edges().get(halfedge.edge())?;
            let reach = widened(tolerance, edge.tolerance())?;
            edges.push((edge.curve(), reach.linear()));
        }
        let mut vertices = Vec::new();
        for vertex in corners {
            let vertex = body.vertices().get(vertex)?;
            let reach = widened(tolerance, vertex.tolerance())?;
            vertices.push((vertex.position(), reach.linear()));
        }
        let speed = speeds[0].max(speeds[1]);
        let region = Region::new(body, surface, &boundary.halfedges, speed, tolerance)?;
        let whole = Cell::around(&region);
        Ok(Self {
            face,
            surface,
            speeds,
            region,
            whole,
            edges,
            vertices,
            stretches: Vec::new(),
            tolerance,
        })
    }

    /// Keeps away from `at` too, as from a vertex that stores `stored`.
    pub(super) fn keep_off(&mut self, at: Point3, stored: Option<f64>) -> Result<(), LocateError> {
        let reach = widened(self.tolerance, stored)?;
        self.vertices.push((at, reach.linear()));
        Ok(())
    }

    /// Keeps away from `curve` too, as from an edge that stores `stored`.
    pub(super) fn keep_off_curve(
        &mut self,
        curve: &'a (dyn Curve + Send + Sync),
        stored: Option<f64>,
    ) -> Result<(), LocateError> {
        let reach = widened(self.tolerance, stored)?;
        self.edges.push((curve, reach.linear()));
        Ok(())
    }

    /// Keeps away from the straight stretch between `ends` too.
    pub(super) fn keep_off_stretch(
        &mut self,
        ends: [Point3; 2],
        stored: Option<f64>,
    ) -> Result<(), LocateError> {
        let reach = widened(self.tolerance, stored)?;
        self.stretches.push((ends, reach.linear()));
        Ok(())
    }

    /// How far in space it is from the middle of a cell to its corners, at most.
    fn reach(&self, cell: Cell) -> f64 {
        (self.speeds[0] * cell.half[0]).hypot(self.speeds[1] * cell.half[1])
    }

    /// About how large the face is.
    pub(super) fn size(&self) -> f64 {
        self.reach(self.whole)
    }

    /// How far `at` is from what is nearest of the edges, the vertices and
    /// `other`, each in its own tolerances.
    fn clearance(&self, at: Point3, other: Option<Point3>) -> Result<f64, LocateError> {
        let other = other.map(|other| (other, self.tolerance.linear()));
        let mut least = f64::INFINITY;
        for &(vertex, reach) in self.vertices.iter().chain(&other) {
            least = least.min((at - vertex).length() / reach);
        }
        for &(curve, reach) in &self.edges {
            let foot = foot_on(curve, at, self.tolerance)?;
            least = least.min((at - foot).length() / reach);
        }
        for &([from, to], reach) in &self.stretches {
            let along = to - from;
            let part = ((at - from).dot(along) / along.dot(along)).clamp(0.0, 1.0);
            least = least.min((at - (from + along * part)).length() / reach);
        }
        Ok(least)
    }

    /// A point that is at least [`WELL_INSIDE`] tolerances from the boundary and
    /// from what is kept off, and as far from `other`. `None` if there is none,
    /// or if the places that are looked at do not find one.
    ///
    /// It looks at the middle of the box around the face in (u, v), and then of
    /// halves of it, across the longer side. From one place to another the
    /// clearance changes by no more than their distance, so a cell that cannot
    /// have a point well inside, or one twice as clear as the best so far, is
    /// not halved. If that leaves none, the best is at least half as clear as
    /// any point is.
    pub(super) fn find(&self, other: Option<Point3>) -> Result<Option<Point3>, LocateError> {
        let mut best: Option<(f64, Point3)> = None;
        let mut cells = vec![self.whole];
        let mut seen = 0;
        while !cells.is_empty() {
            let mut halves = Vec::new();
            for cell in cells {
                if seen >= if best.is_some() { ENOUGH } else { MOST } {
                    return Ok(best.map(|(_, at)| at));
                }
                seen += 1;
                let at = self.surface.evaluate(cell.middle.u, cell.middle.v)?;
                let clear = self.clearance(at, other)?;
                let holds = self.region.holds(cell.middle)?;
                if holds && clear >= best.map_or(WELL_INSIDE, |(least, _)| least.next_up()) {
                    best = Some((clear, at));
                }
                let reach = self.reach(cell) / self.tolerance.linear();
                // From outside, the way to a point of the face crosses its boundary.
                let most = if holds { reach + clear } else { reach - clear };
                if most >= best.map_or(WELL_INSIDE, |(least, _)| 2.0 * least) {
                    halves.extend(cell.halves(self.speeds));
                }
            }
            cells = halves;
        }
        Ok(best.map(|(_, at)| at))
    }
}

impl Cell {
    /// The box around the loops.
    fn around(region: &Region) -> Self {
        let mut low = [f64::INFINITY; 2];
        let mut high = [f64::NEG_INFINITY; 2];
        for corner in region.corners() {
            for (k, x) in [corner.u, corner.v].into_iter().enumerate() {
                low[k] = low[k].min(x);
                high[k] = high[k].max(x);
            }
        }
        let middle = |k: usize| 0.5 * low[k] + 0.5 * high[k];
        let half = |k: usize| 0.5 * high[k] - 0.5 * low[k];
        Self {
            middle: Point2::new(middle(0), middle(1)),
            half: [half(0), half(1)],
        }
    }

    fn halves(self, speeds: [f64; 2]) -> [Self; 2] {
        let k = usize::from(speeds[1] * self.half[1] > speeds[0] * self.half[0]);
        let mut half = self.half;
        half[k] *= 0.5;
        let off = [[half[0], 0.0], [0.0, half[1]]][k];
        [-1.0, 1.0].map(|way| Self {
            middle: Point2::new(self.middle.u + way * off[0], self.middle.v + way * off[1]),
            half,
        })
    }
}
