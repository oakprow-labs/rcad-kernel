//! Checks that the shapes of a [`Body`] fit one another: that its p-curves
//! lie on their surfaces, its vertices at the ends of its curves, and its
//! curves on its surfaces. And that a solid is the right way out.
//! [`Body::validate`] decides none of this.

use crate::collapsed::check_path;
use crate::measure::UNIT_ROUNDOFF;
use crate::validate::{at_larger, follow};
use crate::{
    Body, BodyKind, Edge, Entity, Fault, HalfEdge, Handle, LoopBoundary, Measure, MeasureError,
    Shell, ValidationError,
};
use geometry::{Curve2, GeometryError, ParameterRange, Point2, Surface, Vector2};
use numeric::{Tolerance, coincident};
use std::fmt;

/// What [`Body::validate_geometry`] found wrong.
///
/// Non-exhaustive so that new checks are not a breaking change.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum GeometricError {
    /// [`Body::validate`] failed, so the geometry was not looked at.
    Structure(ValidationError),
    /// Two shapes do not fit.
    Misfit(Misfit),
    /// The volume of a shell of a solid is negative: its faces point into the
    /// material. Until voids are modelled every shell is taken for an outer
    /// one, so this is what the wall of a cavity gives too.
    #[non_exhaustive]
    ShellInsideOut {
        shell: Handle<Shell>,
        /// From [`Body::signed_shell_volume`].
        volume: Measure,
    },
    /// Which way out a shell of a solid is cannot be told: its volume is no
    /// larger than its error, or cannot be measured.
    #[non_exhaustive]
    ShellUndecided {
        shell: Handle<Shell>,
        /// Why [`Body::signed_shell_volume`] has no answer. With
        /// [`MeasureError::ErrorNotReached`], the volume and the error.
        error: MeasureError,
    },
}

/// Two shapes that do not fit, and where it was noticed.
///
/// The same fields for every [`MisfitKind`], so that a caller can report any
/// of them without matching each.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Misfit {
    pub kind: MisfitKind,
    /// Where the fault was noticed; each kind says which entity.
    pub entity: Entity,
    /// How far apart the shapes are: in millimetres (for
    /// [`MisfitKind::PcurvesApart`], the gap in (u, v) scaled by the surface's
    /// speed, at a collapsed side the most it scales to), except for
    /// [`MisfitKind::PcurveRange`] and [`MisfitKind::PcurveOutsideSurface`],
    /// where it is in parameter units. Infinite for
    /// [`MisfitKind::NotEvaluable`].
    pub distance: f64,
    /// Where on the edge: a parameter of the edge's curve, which its p-curves
    /// share.
    pub parameter: f64,
}

/// Which way two shapes do not fit.
///
/// Non-exhaustive so that new checks are not a breaking change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MisfitKind {
    /// A p-curve's parameter range is not exactly that of its edge's curve.
    /// At the halfedge; `parameter` is the start of the curve if the starts
    /// differ, else its end.
    PcurveRange,
    /// A p-curve, or the path of a collapsed side's marker, leaves the (u, v)
    /// domain of its face's surface. At the halfedge. `parameter` is the first
    /// sample outside, or for a marker, where its halfedge starts.
    PcurveOutsideSurface,
    /// A vertex is not at the end of its edge's curve. At the edge, so that
    /// `parameter` refers to it: the curve's start for the edge's first
    /// vertex, its end for the other.
    VertexOffCurve,
    /// The surface at the p-curve is not at the curve. At the halfedge, at the
    /// first sample that is off.
    PcurveOffCurve,
    /// A curve, p-curve or surface could not be evaluated where the check
    /// needed it. At the halfedge, or at the edge for a vertex check. For the
    /// path of a collapsed side, `parameter` is where its halfedge starts.
    NotEvaluable,
    /// Two consecutive p-curves of a loop do not meet: the end of one is not
    /// at the start of the next in (u, v), once the gap is scaled by the
    /// surface's speed at the end. Or, at a collapsed side, one of them does
    /// not meet the path of the side's marker, or the marker is missing. At the
    /// halfedge that ends at the corner; `parameter` is where that halfedge
    /// ends, as a parameter of its curve.
    PcurvesApart,
    /// The surface along a collapsed side's [marker](crate::CollapsedSideMarker)
    /// is not at the vertex, or could not be shown to be. At the halfedge the
    /// marker is on; `parameter` is where that halfedge starts, as a parameter
    /// of its curve.
    CollapsedSideOffVertex,
}

impl From<ValidationError> for GeometricError {
    fn from(error: ValidationError) -> Self {
        Self::Structure(error)
    }
}

impl fmt::Display for GeometricError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Structure(error) => error.fmt(f),
            Self::Misfit(m) => {
                let what = match m.kind {
                    MisfitKind::PcurveRange => "p-curve range differs from the curve's",
                    MisfitKind::PcurveOutsideSurface => "p-curve leaves the surface's domain",
                    MisfitKind::VertexOffCurve => "vertex is off the end of the curve",
                    MisfitKind::PcurveOffCurve => "surface at the p-curve is off the curve",
                    MisfitKind::NotEvaluable => "a shape cannot be evaluated",
                    MisfitKind::PcurvesApart => "consecutive p-curves do not meet",
                    MisfitKind::CollapsedSideOffVertex => "collapsed side leaves its vertex",
                };
                write!(
                    f,
                    "{:?}: {what} (by {} at parameter {})",
                    m.entity, m.distance, m.parameter
                )
            }
            Self::ShellInsideOut { shell, volume } => {
                write!(
                    f,
                    "{shell:?}: inside out, with a volume of {}",
                    volume.value()
                )
            }
            Self::ShellUndecided { shell, error } => {
                write!(f, "{shell:?}: cannot tell which way out it is: ")?;
                match error {
                    MeasureError::ErrorNotReached(best) => write!(
                        f,
                        "the volume, {}, is no larger than its error, {}, \
                         though the shape may still be good",
                        best.value(),
                        best.error()
                    ),
                    other => other.fmt(f),
                }
            }
        }
    }
}

impl std::error::Error for GeometricError {}

/// A halfedge on a face, with the shapes the checks compare.
struct Side<'a> {
    handle: Handle<HalfEdge>,
    edge: &'a Edge,
    pcurve: &'a (dyn Curve2 + Send + Sync),
    surface: &'a (dyn Surface + Send + Sync),
}

impl Side<'_> {
    fn at(&self, kind: MisfitKind, distance: f64, parameter: f64) -> GeometricError {
        misfit(kind, Entity::HalfEdge(self.handle), distance, parameter)
    }

    fn not_evaluable(&self, parameter: f64) -> GeometricError {
        self.at(MisfitKind::NotEvaluable, f64::INFINITY, parameter)
    }
}

fn misfit(kind: MisfitKind, entity: Entity, distance: f64, parameter: f64) -> GeometricError {
    GeometricError::Misfit(Misfit {
        kind,
        entity,
        distance,
        parameter,
    })
}

impl Body {
    /// Number of equal parameter steps each smooth piece of an edge is cut
    /// into by [`validate_geometry`](Self::validate_geometry). The distance is
    /// taken at both ends of every step: 17 points per piece.
    pub const GEOMETRY_SAMPLES_PER_PIECE: usize = 16;

    /// Checks that the shapes of the body fit one another, which
    /// [`validate`](Self::validate) does not: that each p-curve has its edge's
    /// parameter range and stays in its surface's domain, that each vertex is
    /// at the end of its edge's curve, and that the surface at each p-curve is
    /// at the curve. And that every shell of a solid is the right way out.
    ///
    /// Runs [`validate`](Self::validate) first. If that fails, its error comes
    /// back as [`GeometricError::Structure`] and nothing else is checked.
    /// Then, each over the whole body before the next starts, and each
    /// reporting the first fault in storage order:
    ///
    /// 1. every p-curve's parameter range equals its curve's, exactly
    ///    ([`MisfitKind::PcurveRange`]);
    /// 2. every p-curve stays in the surface's (u, v) domain, ends included,
    ///    exactly ([`MisfitKind::PcurveOutsideSurface`]);
    /// 3. every edge's vertices are at the ends of its curve
    ///    ([`MisfitKind::VertexOffCurve`]);
    /// 4. the surface at each p-curve is at the curve
    ///    ([`MisfitKind::PcurveOffCurve`]);
    /// 5. in each loop, each p-curve ends where the next begins
    ///    ([`MisfitKind::PcurvesApart`]);
    /// 6. the path of each [marker](crate::CollapsedSideMarker) stays in the
    ///    surface's domain ([`MisfitKind::PcurveOutsideSurface`]), and the
    ///    surface along it stays at the vertex
    ///    ([`MisfitKind::CollapsedSideOffVertex`]);
    /// 7. every shell of a solid has a positive
    ///    [volume](Self::signed_shell_volume): a negative one is
    ///    [`GeometricError::ShellInsideOut`], and one that is no larger than its
    ///    error, or that cannot be measured,
    ///    [`GeometricError::ShellUndecided`].
    ///
    /// Every comparison of positions is [`numeric::coincident`], so strictly
    /// closer than the limit, decided exactly; a distance exactly at the limit
    /// is a fault. A vertex against the end of a curve is compared at the
    /// larger of the vertex's and the edge's effective tolerances, as
    /// [`validate`](Self::validate) compares two vertices. The surface at a
    /// p-curve against the curve is compared at the edge's alone (a face has
    /// none), plus an allowance for rounding: 64 units of `f64::EPSILON` times
    /// the largest absolute coordinate of the curve's point at that sample,
    /// taken as at least 1. The limit is that sum, rounded to nearest. The
    /// allowance is there because a stored value can be the next `f64` above
    /// the same distance worked out in `f64` another way, as an import stores
    /// it; it is about `1.4e-8` mm at 1 km from the origin. An edge whose
    /// tolerance is a bound on that distance, such as the one of
    /// `fit::fit_pcurve`, stores the next `f64` above the bound, since the
    /// distance can be equal to it. A vertex gets no allowance. An effective
    /// tolerance is the session's `tolerance`, widened to the stored value if
    /// that is larger. The range and the domain have no tolerance: one ulp is a
    /// fault. A halfedge that is free has no p-curve and is not checked.
    ///
    /// Check 5 walks every loop that has edges from the halfedge its boundary
    /// names, each corner in turn and the last back to the first; a loop of
    /// one halfedge has one corner, with itself. The gap from the end of one
    /// p-curve to the start of the next, `(du, dv)`, is scaled by the surface's
    /// first derivatives at the end, `S_u du + S_v dv`, computed in `f64`, and
    /// must be strictly shorter than the largest of the effective tolerances
    /// of the vertex at the corner and of the two edges. The scaling is to
    /// first order, so a large gap on a curved surface is measured along the
    /// tangent plane, not the surface. The gap is not taken in space: on a
    /// surface that comes back on itself, such as a cylinder, two points a
    /// whole turn apart in `u` are one point in space.
    ///
    /// At a collapsed side the speed at the end is zero, and hides any gap. So
    /// at a corner with a [marker](crate::CollapsedSideMarker), and at one
    /// without where the surface's normal is undefined at the end of either
    /// p-curve, check 5 also takes the gap all along the p-curves: moving a
    /// p-curve by the gap must move the surface point, to first order, by less
    /// than the tolerance at every sample. With a marker, the first p-curve is
    /// held to where the path starts and the second to where it ends, each at
    /// the larger of the vertex's tolerance and its own edge's, and not to each
    /// other. Without one, both are held to the gap between them, so a missing
    /// marker is a fault.
    ///
    /// Check 6 takes the markers in the storage order of their halfedges, each
    /// one's domain before its distance. Every point of the path must be
    /// strictly within the vertex's own effective tolerance of the vertex: the
    /// edges on either side do not widen it, and there is no allowance for
    /// rounding. So a marker does not excuse a real side. The distance reported
    /// is the largest found. A `Line2` at constant `u` or `v` on any of this
    /// kernel's surfaces is decided all along, not only at samples, up to
    /// rounding in evaluating the surface. On a spline surface that is by a
    /// bound on pieces of the side, halved at most four times. A side that is
    /// then still in doubt is refused, though it may be inside by a hair; the
    /// distance is then that of a control point. A slanted path, one that is
    /// not a `Line2` and one on another type of surface are sampled as below.
    /// A slanted `Line2` on a plane needs no more than its ends.
    ///
    /// Checks 2 and 4 sample, and so does check 5 at a collapsed side. The edge
    /// is cut into smooth pieces at the breaks of its curve and of the p-curve,
    /// and each piece into
    /// [`GEOMETRY_SAMPLES_PER_PIECE`](Self::GEOMETRY_SAMPLES_PER_PIECE) equal
    /// steps of its parameter. The ends of a piece are taken exactly. So a
    /// bump between two samples, or a p-curve that leaves the domain and comes
    /// back between them, is missed. Check 6 samples a marker's path in the same
    /// way, cut at the path's own breaks. Nor does this find a face that crosses
    /// itself or another. Bounds that cannot miss are for phase 5.
    ///
    /// Check 7 is last, since a volume means nothing while a loop is open. It
    /// goes shell by shell, because a block with a cavity turned the wrong way
    /// still has a positive volume as a whole. It does not look at where the
    /// shells are: until voids are modelled each is taken for an outer one, so
    /// the wall of a cavity is a fault, and a shell inside another that faces
    /// outward is not. The volume is an integral whose error is an estimate, as
    /// [`Measure`] says. So a good solid can be undecided, if a spline has
    /// weights far apart (from about a hundred or a thousand times, depending on
    /// the shape) or if the solid has next to no thickness. The check takes far
    /// longer than the others on a spline face with many knots in both
    /// directions. See [`signed_shell_volume`](Self::signed_shell_volume). A
    /// [`Sheet`](crate::BodyKind::Sheet) has no way out and is not judged, open
    /// or closed.
    ///
    /// A shape that cannot be evaluated where one of the checks 1 to 6 needs it
    /// is [`MisfitKind::NotEvaluable`], with an infinite distance.
    pub fn validate_geometry(&self, tolerance: Tolerance) -> Result<(), GeometricError> {
        self.validate(tolerance)?;
        let sides = self.sides()?;
        for side in &sides {
            check_range(side)?;
        }
        let mut sampled = Vec::with_capacity(sides.len());
        for side in &sides {
            sampled.push(check_domain(side)?);
        }
        self.check_vertex_ends(tolerance)?;
        for (side, points) in sides.iter().zip(&sampled) {
            self.check_surface_at_pcurve(side, points, tolerance)?;
        }
        self.check_corners(tolerance)?;
        self.check_collapsed_sides(&sides, tolerance)?;
        self.check_way_out()
    }

    /// Every halfedge on a face, in storage order.
    fn sides(&self) -> Result<Vec<Side<'_>>, GeometricError> {
        let mut sides = Vec::new();
        for (handle, halfedge) in self.halfedges.iter() {
            let (Some(bound), Some(pcurve)) = (halfedge.parent_loop(), halfedge.pcurve()) else {
                continue;
            };
            let entity = Entity::HalfEdge(handle);
            let face = follow(&self.loops, bound, entity)?.face;
            sides.push(Side {
                handle,
                edge: follow(&self.edges, halfedge.edge, entity)?,
                pcurve,
                surface: follow(&self.faces, face, entity)?.surface(),
            });
        }
        Ok(sides)
    }

    /// That each edge's vertices are at the ends of its curve.
    fn check_vertex_ends(&self, tolerance: Tolerance) -> Result<(), GeometricError> {
        for (handle, edge) in self.edges.iter() {
            let entity = Entity::Edge(handle);
            let first = follow(&self.halfedges, edge.halfedge, entity)?;
            let last = follow(&self.halfedges, first.twin, entity)?;
            let domain = edge.curve().domain();
            let at_edge = effective(tolerance, edge.tolerance, entity)?;
            for (vertex, end) in [(first.origin, domain.start()), (last.origin, domain.end())] {
                let vertex = follow(&self.vertices, vertex, entity)?;
                let at = at_larger(effective(tolerance, vertex.tolerance, entity)?, at_edge);
                let Ok(on_curve) = edge.curve().evaluate(end) else {
                    return Err(misfit(MisfitKind::NotEvaluable, entity, f64::INFINITY, end));
                };
                let (a, b) = (point(vertex.position), point(on_curve));
                match coincident(a, b, at) {
                    Some(true) => {}
                    Some(false) => {
                        let gap = vertex.position - on_curve;
                        return Err(misfit(
                            MisfitKind::VertexOffCurve,
                            entity,
                            gap.length(),
                            end,
                        ));
                    }
                    None => {
                        return Err(misfit(MisfitKind::NotEvaluable, entity, f64::INFINITY, end));
                    }
                }
            }
        }
        Ok(())
    }

    /// That in every loop each p-curve ends where the next begins, or where
    /// the path along a collapsed side between them does.
    fn check_corners(&self, tolerance: Tolerance) -> Result<(), GeometricError> {
        for (handle, bound) in self.loops.iter() {
            let LoopBoundary::HalfEdges(first) = bound.boundary else {
                continue;
            };
            let entity = Entity::Loop(handle);
            let surface = follow(&self.faces, bound.face, entity)?.surface();
            let mut at = first;
            loop {
                let next = follow(&self.halfedges, at, entity)?.next;
                self.check_corner(at, next, surface, tolerance)?;
                at = next;
                if at == first {
                    break;
                }
            }
        }
        Ok(())
    }

    /// That `halfedge`'s p-curve ends where `next`'s begins, to within the
    /// tolerance once the gap is scaled by the surface's speed at the end.
    ///
    /// On a collapsed side that speed is zero, so there the gap is scaled all
    /// along both p-curves. With a marker there are two gaps, from the first
    /// p-curve to the marker's path and from the path to the second.
    fn check_corner(
        &self,
        halfedge: Handle<HalfEdge>,
        next: Handle<HalfEdge>,
        surface: &(dyn Surface + Send + Sync),
        tolerance: Tolerance,
    ) -> Result<(), GeometricError> {
        let entity = Entity::HalfEdge(halfedge);
        let (ending, starting) = (
            follow(&self.halfedges, halfedge, entity)?,
            follow(&self.halfedges, next, entity)?,
        );
        let (Some(pcurve), Some(next_pcurve)) = (ending.pcurve(), starting.pcurve()) else {
            return Ok(());
        };
        let (edge, next_edge) = (
            follow(&self.edges, ending.edge, entity)?,
            follow(&self.edges, starting.edge, entity)?,
        );
        // A p-curve shares its curve's parameter, so a halfedge that runs
        // against its curve ends at the curve's start.
        let domain = edge.curve().domain();
        let end = if edge.halfedge == halfedge {
            domain.end()
        } else {
            domain.start()
        };
        let begin = start_parameter(next_edge, next);
        let not_evaluable = || misfit(MisfitKind::NotEvaluable, entity, f64::INFINITY, end);
        let require_small = |points: &[Point2], gap: Vector2, at: Tolerance| {
            let shift = Shift::new(surface, points, gap, at).ok_or_else(not_evaluable)?;
            if shift.within {
                Ok(())
            } else {
                let kind = MisfitKind::PcurvesApart;
                Err(misfit(kind, entity, shift.farthest, end))
            }
        };
        let (Ok(from), Ok(to)) = (pcurve.evaluate(end), next_pcurve.evaluate(begin)) else {
            return Err(not_evaluable());
        };
        let corner = follow(&self.vertices, starting.origin, entity)?;
        let at_corner = effective(tolerance, corner.tolerance, entity)?;
        let at_edge = at_larger(at_corner, effective(tolerance, edge.tolerance, entity)?);
        let at_next = at_larger(
            at_corner,
            effective(tolerance, next_edge.tolerance, entity)?,
        );
        let (gap, next_gap) = if let Some(marker) = starting.collapsed_side() {
            let (entry, exit) = marker.entry_and_exit();
            let path = marker.pcurve();
            let (Ok(entry), Ok(exit)) = (path.evaluate(entry), path.evaluate(exit)) else {
                return Err(not_evaluable());
            };
            (between(from, entry), between(exit, to))
        } else {
            let gap = between(from, to);
            require_small(&[from], gap, at_larger(at_edge, at_next))?;
            if !has_no_normal(surface, from) && !has_no_normal(surface, to) {
                return Ok(());
            }
            (gap, gap)
        };
        for (edge, pcurve, gap, at) in [
            (edge, pcurve, gap, at_edge),
            (next_edge, next_pcurve, next_gap, at_next),
        ] {
            let points: Result<Vec<_>, _> = edge_times(edge, pcurve)
                .into_iter()
                .map(|t| pcurve.evaluate(t))
                .collect();
            require_small(&points.map_err(|_| not_evaluable())?, gap, at)?;
        }
        Ok(())
    }

    /// That each marker's path stays at the vertex of its collapsed side, at
    /// that vertex's tolerance.
    fn check_collapsed_sides(
        &self,
        sides: &[Side<'_>],
        tolerance: Tolerance,
    ) -> Result<(), GeometricError> {
        for side in sides {
            let entity = Entity::HalfEdge(side.handle);
            let halfedge = follow(&self.halfedges, side.handle, entity)?;
            let Some(marker) = halfedge.collapsed_side() else {
                continue;
            };
            let vertex = follow(&self.vertices, halfedge.origin, entity)?;
            let at = effective(tolerance, vertex.tolerance, entity)?;
            check_path(marker.pcurve(), side.surface, vertex.position, at).map_err(
                |(kind, distance)| side.at(kind, distance, start_parameter(side.edge, side.handle)),
            )?;
        }
        Ok(())
    }

    /// That every shell of a solid has a positive volume.
    fn check_way_out(&self) -> Result<(), GeometricError> {
        if self.kind != BodyKind::Solid {
            return Ok(());
        }
        for (shell, _) in self.shells.iter() {
            match self.signed_shell_volume(shell) {
                Ok(volume) if volume.value() > 0.0 => {}
                Ok(volume) => return Err(GeometricError::ShellInsideOut { shell, volume }),
                Err(error) => return Err(GeometricError::ShellUndecided { shell, error }),
            }
        }
        Ok(())
    }

    /// That the surface at each sample of the p-curve is at the curve, at the
    /// edge's tolerance plus the allowance for rounding.
    fn check_surface_at_pcurve(
        &self,
        side: &Side<'_>,
        points: &[(f64, Point2)],
        tolerance: Tolerance,
    ) -> Result<(), GeometricError> {
        let at = effective(
            tolerance,
            side.edge.tolerance,
            Entity::HalfEdge(side.handle),
        )?;
        for &(t, uv) in points {
            let (Ok(on_surface), Ok(on_curve)) = (
                side.surface.evaluate(uv.u, uv.v),
                side.edge.curve().evaluate(t),
            ) else {
                return Err(side.not_evaluable(t));
            };
            let Ok(limit) = at.with_linear_at_least(at.linear() + rounding(on_curve)) else {
                return Err(side.not_evaluable(t));
            };
            match coincident(point(on_surface), point(on_curve), limit) {
                Some(true) => {}
                Some(false) => {
                    let gap = on_surface - on_curve;
                    return Err(side.at(MisfitKind::PcurveOffCurve, gap.length(), t));
                }
                None => return Err(side.not_evaluable(t)),
            }
        }
        Ok(())
    }
}

/// How far moving points of a surface by a gap in (u, v) moves them in space,
/// to first order: `S_u du + S_v dv`.
struct Shift {
    /// The farthest that any of the points moves.
    farthest: f64,
    /// Whether every point moves by strictly less than the tolerance.
    within: bool,
}

impl Shift {
    /// `None` where the surface has no derivatives, or they overflow.
    fn new(
        surface: &(dyn Surface + Send + Sync),
        points: &[Point2],
        gap: Vector2,
        at: Tolerance,
    ) -> Option<Self> {
        let mut shift = Self {
            farthest: 0.0,
            within: true,
        };
        for uv in points {
            let slopes = surface.derivatives(uv.u, uv.v, 1).ok()?;
            let moved = slopes.get(1, 0)? * gap.u + slopes.get(0, 1)? * gap.v;
            shift.within &= coincident([0.0; 3], [moved.x, moved.y, moved.z], at)?;
            shift.farthest = shift.farthest.max(moved.length());
        }
        Some(shift)
    }
}

/// The step in (u, v) from one point to another.
fn between(from: Point2, to: Point2) -> Vector2 {
    Vector2::new(to.u - from.u, to.v - from.v)
}

/// Whether the surface is degenerate at a point, as at a cone's apex.
fn has_no_normal(surface: &(dyn Surface + Send + Sync), at: Point2) -> bool {
    matches!(
        surface.normal(at.u, at.v),
        Err(GeometryError::UndefinedNormal { .. })
    )
}

/// How many roundings, each [`UNIT_ROUNDOFF`] of the largest coordinate, the
/// surface at a p-curve may be off its curve beyond the edge's tolerance:
/// `64 * f64::EPSILON`. The check evaluates a p-curve, a surface and a curve,
/// each a few roundings (`measure` takes a surface point as 8), and the stored
/// value it is compared with was worked out another way.
const ROUNDOFFS: f64 = 128.0;

/// The allowance for rounding at a point of a curve: [`ROUNDOFFS`] times
/// [`UNIT_ROUNDOFF`] times its largest absolute coordinate, at least 1. Exact,
/// as `ROUNDOFFS * UNIT_ROUNDOFF` is a power of two.
fn rounding(p: geometry::Point3) -> f64 {
    let largest = [p.x, p.y, p.z]
        .into_iter()
        .fold(1.0_f64, |most, c| most.max(c.abs()));
    ROUNDOFFS * UNIT_ROUNDOFF * largest
}

/// That the p-curve's range is exactly its curve's.
fn check_range(side: &Side<'_>) -> Result<(), GeometricError> {
    let (want, have) = (side.edge.curve().domain(), side.pcurve.domain());
    if have == want {
        return Ok(());
    }
    let (end, distance) = if have.start() == want.start() {
        (want.end(), (have.end() - want.end()).abs())
    } else {
        (want.start(), (have.start() - want.start()).abs())
    };
    Err(side.at(MisfitKind::PcurveRange, distance, end))
}

/// That the p-curve stays in the surface's domain at every sample. Gives the
/// samples, ascending, with the p-curve's value at each.
fn check_domain(side: &Side<'_>) -> Result<Vec<(f64, Point2)>, GeometricError> {
    let times = edge_times(side.edge, side.pcurve);
    sample_in_domain(side.pcurve, side.surface, times)
        .map_err(|(kind, distance, t)| side.at(kind, distance, t))
}

/// The p-curve's value at each of `times`. If one is outside the surface's
/// domain or cannot be had, the kind of fault, the distance and the time.
pub(crate) fn sample_in_domain(
    pcurve: &(dyn Curve2 + Send + Sync),
    surface: &(dyn Surface + Send + Sync),
    times: Vec<f64>,
) -> Result<Vec<(f64, Point2)>, (MisfitKind, f64, f64)> {
    let (u_domain, v_domain) = (surface.u_domain(), surface.v_domain());
    times
        .into_iter()
        .map(|t| {
            let Ok(uv) = pcurve.evaluate(t) else {
                return Err((MisfitKind::NotEvaluable, f64::INFINITY, t));
            };
            let excess = outside(u_domain, uv.u).max(outside(v_domain, uv.v));
            if excess > 0.0 {
                return Err((MisfitKind::PcurveOutsideSurface, excess, t));
            }
            Ok((t, uv))
        })
        .collect()
}

/// How far `x` is outside `range`, which is zero for the ends and inside.
fn outside(range: ParameterRange, x: f64) -> f64 {
    if range.check(x).is_ok() {
        0.0
    } else if x < range.start() {
        range.start() - x
    } else if x > range.end() {
        x - range.end()
    } else {
        // NaN: outside by no measure.
        f64::INFINITY
    }
}

/// The parameter of the edge's curve where one of its halfedges starts. A
/// halfedge that runs against the curve starts at the curve's end.
fn start_parameter(edge: &Edge, halfedge: Handle<HalfEdge>) -> f64 {
    let domain = edge.curve().domain();
    if edge.halfedge == halfedge {
        domain.start()
    } else {
        domain.end()
    }
}

/// The parameters where an edge is sampled, cut at the breaks of its curve and
/// of the p-curve.
fn edge_times(edge: &Edge, pcurve: &dyn Curve2) -> Vec<f64> {
    let mut breaks = edge.curve().breaks();
    breaks.extend(pcurve.breaks());
    sample_times(edge.curve().domain(), breaks)
}

/// The parameters where a curve is sampled, ascending: the ends of every
/// smooth piece and the steps between, each break once. The pieces are cut at
/// the breaks that are strictly inside the domain.
pub(crate) fn sample_times(domain: ParameterRange, breaks: Vec<f64>) -> Vec<f64> {
    let (first, last) = (domain.start(), domain.end());
    let mut cuts: Vec<f64> = breaks
        .into_iter()
        .filter(|&b| first < b && b < last)
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts.push(last);
    let steps = Body::GEOMETRY_SAMPLES_PER_PIECE;
    let mut times = vec![first];
    let mut start = first;
    for end in cuts {
        for i in 1..steps {
            // `i / steps` is exact, as `steps` is a power of two.
            times.push(start + (end - start) * (i as f64 / steps as f64));
        }
        times.push(end);
        start = end;
    }
    times
}

/// The tolerance in force on an entity: the session's, widened to the entity's
/// stored value if that is larger.
fn effective(
    session: Tolerance,
    stored: Option<f64>,
    entity: Entity,
) -> Result<Tolerance, GeometricError> {
    match stored {
        None => Ok(session),
        // `validate` has passed the stored value, so this cannot fail; the
        // error is defence in depth, not a path the API can reach.
        Some(x) => session.with_linear_at_least(x).map_err(|_| {
            GeometricError::Structure(ValidationError {
                fault: Fault::ToleranceTooLoose,
                entity,
            })
        }),
    }
}

pub(crate) fn point(p: geometry::Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}
