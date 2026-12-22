//! Checks that the shapes of a [`Body`] fit one another: that its p-curves
//! lie on their surfaces, its vertices at the ends of its curves, and its
//! curves on its surfaces. [`Body::validate`] decides none of this.

use crate::measure::UNIT_ROUNDOFF;
use crate::validate::{at_larger, follow};
use crate::{Body, Edge, Entity, Fault, HalfEdge, Handle, LoopBoundary, ValidationError};
use geometry::{Curve, Curve2, ParameterRange, Point2, Surface};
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
    /// speed), except for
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
    /// A p-curve leaves the (u, v) domain of its face's surface. At the
    /// halfedge, at the first sample outside.
    PcurveOutsideSurface,
    /// A vertex is not at the end of its edge's curve. At the edge, so that
    /// `parameter` refers to it: the curve's start for the edge's first
    /// vertex, its end for the other.
    VertexOffCurve,
    /// The surface at the p-curve is not at the curve. At the halfedge, at the
    /// first sample that is off.
    PcurveOffCurve,
    /// A curve, p-curve or surface could not be evaluated where the check
    /// needed it. At the halfedge, or at the edge for a vertex check.
    NotEvaluable,
    /// Two consecutive p-curves of a loop do not meet: the end of one is not
    /// at the start of the next in (u, v), once the gap is scaled by the
    /// surface's speed at the end. At the halfedge that ends at the corner;
    /// `parameter` is where that halfedge ends, as a parameter of its curve.
    PcurvesApart,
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
                };
                write!(
                    f,
                    "{:?}: {what} (by {} at parameter {})",
                    m.entity, m.distance, m.parameter
                )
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
    /// at the curve.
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
    ///    ([`MisfitKind::PcurvesApart`]).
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
    /// it; it is about `1.4e-8` mm at 1 km from the origin. A vertex gets no
    /// allowance. An effective tolerance is the session's `tolerance`, widened
    /// to the stored value if that is larger. The range and the domain have no
    /// tolerance: one ulp is a fault. A halfedge that is free has no p-curve
    /// and is not checked.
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
    /// Checks 2 and 4 sample. The edge is cut into smooth pieces at the breaks
    /// of its curve and of the p-curve, and each piece into
    /// [`GEOMETRY_SAMPLES_PER_PIECE`](Self::GEOMETRY_SAMPLES_PER_PIECE) equal
    /// steps of its parameter. The ends of a piece are taken exactly. So a
    /// bump between two samples, or a p-curve that leaves the domain and comes
    /// back between them, is missed. Nor does this find a face that crosses
    /// itself or another. Bounds that cannot miss are for phase 5.
    ///
    /// A shape that cannot be evaluated where a check needs it is
    /// [`MisfitKind::NotEvaluable`], with an infinite distance.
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
        self.check_corners(tolerance)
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

    /// That in every loop each p-curve ends where the next begins.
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
                if !self.corner_gap_allowed(at, next) {
                    self.check_corner(at, next, surface, tolerance)?;
                }
                at = next;
                if at == first {
                    break;
                }
            }
        }
        Ok(())
    }

    /// Whether the corner where `next` starts, after `halfedge`, is crossed by
    /// a collapsed side, so that the two p-curves need not meet there. A
    /// body can hold a marker for this (P4-18), but the check does not read
    /// it yet (P4-19), so no corner is allowed a gap.
    fn corner_gap_allowed(&self, _halfedge: Handle<HalfEdge>, _next: Handle<HalfEdge>) -> bool {
        false
    }

    /// That `halfedge`'s p-curve ends where `next`'s begins, to within the
    /// tolerance once the gap is scaled by the surface's speed at the end.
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
        let (domain, next_domain) = (edge.curve().domain(), next_edge.curve().domain());
        let end = if edge.halfedge == halfedge {
            domain.end()
        } else {
            domain.start()
        };
        let begin = if next_edge.halfedge == next {
            next_domain.start()
        } else {
            next_domain.end()
        };
        let not_evaluable = || misfit(MisfitKind::NotEvaluable, entity, f64::INFINITY, end);
        let (Ok(from), Ok(to)) = (pcurve.evaluate(end), next_pcurve.evaluate(begin)) else {
            return Err(not_evaluable());
        };
        let Ok(slopes) = surface.derivatives(from.u, from.v, 1) else {
            return Err(not_evaluable());
        };
        let (Some(s_u), Some(s_v)) = (slopes.get(1, 0), slopes.get(0, 1)) else {
            return Err(not_evaluable());
        };
        let gap = s_u * (to.u - from.u) + s_v * (to.v - from.v);
        let corner = follow(&self.vertices, starting.origin, entity)?;
        let at = at_larger(
            at_larger(
                effective(tolerance, corner.tolerance, entity)?,
                effective(tolerance, edge.tolerance, entity)?,
            ),
            effective(tolerance, next_edge.tolerance, entity)?,
        );
        match coincident([0.0; 3], [gap.x, gap.y, gap.z], at) {
            Some(true) => Ok(()),
            Some(false) => Err(misfit(MisfitKind::PcurvesApart, entity, gap.length(), end)),
            None => Err(not_evaluable()),
        }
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
    let (u_domain, v_domain) = (side.surface.u_domain(), side.surface.v_domain());
    let times = sample_times(side.edge.curve(), side.pcurve);
    let mut points = Vec::with_capacity(times.len());
    for t in times {
        let Ok(uv) = side.pcurve.evaluate(t) else {
            return Err(side.not_evaluable(t));
        };
        let excess = outside(u_domain, uv.u).max(outside(v_domain, uv.v));
        if excess > 0.0 {
            return Err(side.at(MisfitKind::PcurveOutsideSurface, excess, t));
        }
        points.push((t, uv));
    }
    Ok(points)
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

/// The parameters where an edge is sampled, ascending: the ends of every
/// smooth piece and the steps between, each break once. The pieces are cut at
/// the breaks of the curve and of the p-curve that are strictly inside the
/// curve's domain.
fn sample_times(curve: &dyn Curve, pcurve: &dyn Curve2) -> Vec<f64> {
    let domain = curve.domain();
    let (first, last) = (domain.start(), domain.end());
    let mut cuts: Vec<f64> = curve
        .breaks()
        .into_iter()
        .chain(pcurve.breaks())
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

fn point(p: geometry::Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}
