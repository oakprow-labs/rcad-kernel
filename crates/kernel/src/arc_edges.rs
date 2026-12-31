//! The edges that the new arcs of a boolean become: each arc with one curve and
//! a p-curve on each of its two faces, on exactly the range of the arc.

use crate::edge_contacts::{EdgeContact, Lie, Place, foot};
use crate::face_groups::face_of;
use crate::new_arcs::NewArc;
use crate::split_edges::SplitEdges;
use crate::split_faces::SplitFaceError;
use crate::{BooleanFault, EntityRef};
use geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Ellipse, Ellipse2, Line2, ParameterRange, Plane,
    Point2, Point3, Surface, Vector2, closed_form_pcurve,
};
use intersect::IntersectionCurve;
use numeric::{Tolerance, coincident};
use nurbs::{NurbsCurve, NurbsCurve2};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;
use topology::{Body, Edge, Entity, Face, HalfEdge, Handle, StableId, TopologyError};

type SharedCurve = Arc<dyn Curve + Send + Sync>;
pub(crate) type SharedPcurve = Arc<dyn Curve2 + Send + Sync>;

/// How near the end of a closed curve's domain an arc that begins or ends there
/// is taken to do so exactly, in units of the rounding of that end (`<=`).
const AT_END: f64 = 64.0;

/// How far a closed curve that is run past its end may be from a full turn
/// long, in radians (`<=`).
const TURN_SLACK: f64 = 1e-12;

/// An arc as an edge. It is one object, for the pieces of both bodies.
#[derive(Clone)]
pub(crate) struct ArcEdge {
    /// A face of the first body and a face of the second, and their names.
    pub(crate) faces: [Handle<Face>; 2],
    pub(crate) names: [EntityRef; 2],
    /// The vertices where `curve` starts and ends, as [`NewArc::ends`].
    pub(crate) ends: Option<[usize; 2]>,
    pub(crate) curve: SharedCurve,
    /// On each face's surface and inside its domain at both ends, with the
    /// range of `curve`.
    pub(crate) pcurves: [SharedPcurve; 2],
    /// The tolerance that the edge must store, if it needs one.
    pub(crate) tolerance: Option<f64>,
    /// For an arc that is already an edge: of which operands.
    pub(crate) held: Option<Held>,
    /// For an arc along a contact, as [`EdgeContact::sides`].
    pub(crate) sides: Option<[[Lie; 2]; 2]>,
}

/// The operands that already have an arc as an edge. In each, the halfedge of
/// its cut body that runs the way the arc's curve does stands for the arc. The
/// face there is not split, and the arc's name for the operand is that of the
/// edge.
#[derive(Clone)]
pub(crate) enum Held {
    /// The edge is of one operand only, and the other's face is split.
    One(usize, Handle<HalfEdge>),
    /// Both have it, and neither is split.
    Both {
        halfedges: [Handle<HalfEdge>; 2],
        /// The second operand's p-curves along the arc's curve: on the face of
        /// its halfedge, and on the face of that one's twin.
        pcurves: [SharedPcurve; 2],
    },
}

impl Held {
    /// The halfedge of the operand `side` that stands for the arc, if it has
    /// the edge.
    pub(crate) fn of(&self, side: usize) -> Option<Handle<HalfEdge>> {
        match self {
            Self::One(of, halfedge) => (*of == side).then_some(*halfedge),
            Self::Both { halfedges, .. } => halfedges.get(side).copied(),
        }
    }
}

/// A curve and its two p-curves on one range.
struct Shapes {
    curve: SharedCurve,
    pcurves: [SharedPcurve; 2],
}

impl Shapes {
    fn restricted(
        &self,
        range: ParameterRange,
        tolerance: Tolerance,
    ) -> Result<Self, SplitFaceError> {
        let [first, second] = &self.pcurves;
        Ok(Self {
            curve: self.curve.restricted(range, tolerance)?,
            pcurves: [first.restricted(range)?, second.restricted(range)?],
        })
    }

    /// Whether either p-curve is outside its surface's domain at `t`.
    fn outside(&self, surfaces: [&dyn Surface; 2], t: f64) -> Result<bool, SplitFaceError> {
        for (pcurve, surface) in self.pcurves.iter().zip(surfaces) {
            let at = pcurve.evaluate(t)?;
            if surface.u_domain().check(at.u).is_err() || surface.v_domain().check(at.v).is_err() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The first parameter from the end `from` on, `towards` the other end,
    /// where no p-curve is outside its surface's domain. `None` if there is
    /// none in the first half.
    fn inside_from(
        &self,
        surfaces: [&dyn Surface; 2],
        from: f64,
        towards: f64,
    ) -> Result<Option<f64>, SplitFaceError> {
        if !self.outside(surfaces, from)? {
            return Ok(Some(from));
        }
        let domain = self.curve.domain();
        let (mut out, mut inside) = (0.0, least_step(domain));
        while self.outside(surfaces, from + towards * inside)? {
            (out, inside) = (inside, 2.0 * inside);
            if inside > 0.5 * domain.length() {
                return Ok(None);
            }
        }
        loop {
            let middle = 0.5 * (out + inside);
            if inside - out <= least_step(domain) {
                return Ok(Some(from + towards * inside));
            }
            if self.outside(surfaces, from + towards * middle)? {
                out = middle;
            } else {
                inside = middle;
            }
        }
    }

    /// Whether the curve is within the tolerance of one point at `a` and `b`.
    fn moves_under(&self, a: f64, b: f64, tolerance: Tolerance) -> bool {
        let at = |t| self.curve.evaluate(t);
        matches!((at(a), at(b)), (Ok(a), Ok(b)) if near(a, b, tolerance))
    }
}

/// The edges of `arcs`, in their order. `first` and `second` are the operands
/// they were made for.
pub(crate) fn arc_edges(
    first: &Body,
    second: &Body,
    arcs: &[NewArc],
    tolerance: Tolerance,
) -> Result<Vec<ArcEdge>, SplitFaceError> {
    let mut edges = Vec::with_capacity(arcs.len());
    for arc in arcs {
        let [a, b] = arc.faces;
        let names = [
            EntityRef::face(first.faces().id(a)?),
            EntityRef::face(second.faces().id(b)?),
        ];
        let surfaces: [&dyn Surface; 2] = [
            first.faces().get(a)?.surface(),
            second.faces().get(b)?.surface(),
        ];
        let (shapes, error) = shapes_of(arc, names, surfaces, tolerance)?;
        let Shapes { curve, pcurves } = held(shapes, names, surfaces, tolerance)?;
        // An error of just the tolerance is not under it.
        let loose = (error >= tolerance.linear()).then(|| error.next_up());
        edges.push(ArcEdge {
            faces: arc.faces,
            names,
            ends: arc.ends,
            curve,
            pcurves,
            tolerance: arc.tolerance.into_iter().chain(loose).reduce(f64::max),
            held: None,
            sides: None,
        });
    }
    Ok(edges)
}

/// The arcs of the contacts where the bodies cross, in the order of the
/// contacts. Each is along a straight edge of an operand, and takes the curve
/// and range of the piece of that edge in `cuts`, which are the two operands
/// with their edges cut at the new vertices. Where both operands have an edge
/// there, it is the first's.
///
/// `contacts` are those that
/// [`touching_contacts`](crate::edge_contacts::touching_contacts) gave.
pub(crate) fn contact_edges(
    operands: [&Body; 2],
    cuts: [&SplitEdges; 2],
    contacts: &[EdgeContact],
    tolerance: Tolerance,
) -> Result<Vec<ArcEdge>, SplitFaceError> {
    let mut edges = Vec::new();
    for contact in contacts.iter().filter(|contact| contact.crosses) {
        let edge = match contact.of {
            [Place::On(edge), Place::In(face)] => {
                let on = (0, edge, face);
                edge_in_face(operands, cuts, contact, on, tolerance)?
            }
            [Place::In(face), Place::On(edge)] => {
                let on = (1, edge, face);
                edge_in_face(operands, cuts, contact, on, tolerance)?
            }
            [Place::On(first), Place::On(second)] => {
                edge_on_edge(operands, cuts, contact.ends, [first, second], tolerance)?
            }
            [Place::In(_), Place::In(_)] => continue,
        };
        edges.push(ArcEdge {
            sides: Some(contact.sides),
            ..edge
        });
    }
    Ok(edges)
}

/// The curve of the edge of `halfedge` in `body`, on its domain.
fn curve_of(
    body: &Body,
    halfedge: Handle<HalfEdge>,
    tolerance: Tolerance,
) -> Result<SharedCurve, SplitFaceError> {
    let edge = body.edges().get(body.halfedges().get(halfedge)?.edge())?;
    let whole = edge.curve();
    Ok(whole.restricted(whole.domain(), tolerance)?)
}

/// The arc along an edge of the operand `side` that is inside `face` of the
/// other.
fn edge_in_face(
    operands: [&Body; 2],
    cuts: [&SplitEdges; 2],
    contact: &EdgeContact,
    (side, edge, face): (usize, Handle<Edge>, Handle<Face>),
    tolerance: Tolerance,
) -> Result<ArcEdge, SplitFaceError> {
    let (cut, other) = (cuts[side], operands[1 - side]);
    let id = operands[side].edges().id(edge)?;
    let middle = contact.range.map(|[from, to]| 0.5 * (from + to));
    let (halfedge, ends) = piece(cut, id, contact.ends, middle)?;
    let curve = curve_of(&cut.body, halfedge, tolerance)?;
    let mut names = [EntityRef::face(other.faces().id(face)?); 2];
    names[side] = EntityRef::edge(id);
    let surface = other.faces().get(face)?.surface();
    let (pcurve, off) = if middle.is_some() {
        pcurve_on_plane(surface, &curve, names, tolerance)?
    } else {
        let places = places_on(surface, &curve, names, tolerance)?;
        line_through(surface, places, &curve, names)?
    };
    Ok(ArcEdge {
        // Only the other operand's face is split, so only it is read.
        faces: [face; 2],
        names,
        ends: Some(ends),
        curve,
        // The one of the operand that has the edge is not used.
        pcurves: [pcurve.clone(), pcurve],
        tolerance: stored(off, names, tolerance)?,
        held: Some(Held::One(side, halfedge)),
        sides: None,
    })
}

/// The arc along an edge of each operand. The curve is the first's, and the
/// second's faces get p-curves along it between the ends of those they had.
fn edge_on_edge(
    operands: [&Body; 2],
    cuts: [&SplitEdges; 2],
    between: [usize; 2],
    edges: [Handle<Edge>; 2],
    tolerance: Tolerance,
) -> Result<ArcEdge, SplitFaceError> {
    let ids = [
        operands[0].edges().id(edges[0])?,
        operands[1].edges().id(edges[1])?,
    ];
    let names = ids.map(EntityRef::edge);
    let (first, ends) = piece(cuts[0], ids[0], between, None)?;
    let (own, its_ends) = piece(cuts[1], ids[1], between, None)?;
    let body = &cuts[1].body;
    let turned = its_ends != ends;
    let twin = body.halfedges().get(own)?.twin();
    let halfedges = [first, if turned { twin } else { own }];
    let curve = curve_of(&cuts[0].body, first, tolerance)?;
    let beside = [halfedges[1], body.halfedges().get(halfedges[1])?.twin()];
    let mut pcurves = Vec::with_capacity(2);
    let mut off: f64 = 0.0;
    for halfedge in beside {
        let surface = body.faces().get(face_of(body, halfedge)?)?.surface();
        // Its own ends, which on a seam are on the turn that this side has.
        let old = body.halfedges().get(halfedge)?.pcurve();
        let old = old.ok_or(TopologyError::FreeHalfEdge)?;
        let domain = old.domain();
        let mut places = [old.evaluate(domain.start())?, old.evaluate(domain.end())?];
        if turned {
            places.reverse();
        }
        let (pcurve, gap) = line_through(surface, places, &curve, names)?;
        pcurves.push(pcurve);
        off = off.max(gap);
    }
    let tolerance = stored(off, names, tolerance)?;
    let faces = [face_of(&cuts[0].body, first)?, face_of(body, halfedges[1])?];
    let [one, two] = [pcurves[0].clone(), pcurves[1].clone()];
    Ok(ArcEdge {
        // Neither face is split, so these are not read.
        faces,
        names,
        ends: Some(ends),
        curve,
        pcurves: [one.clone(), one.clone()],
        tolerance,
        held: Some(Held::Both {
            halfedges,
            pcurves: [one, two],
        }),
        sides: None,
    })
}

/// The tolerance that an edge must store to reach `off` from its curve, if
/// any: an error of just the tolerance is not under it.
fn stored(
    off: f64,
    names: [EntityRef; 2],
    tolerance: Tolerance,
) -> Result<Option<f64>, SplitFaceError> {
    if off < tolerance.linear() {
        return Ok(None);
    }
    let stored = off.next_up();
    if stored > tolerance.max_entity_linear() {
        let from = names.to_vec();
        let fault = BooleanFault::ToleranceExceeded { from };
        return Err(SplitFaceError::Fault(fault));
    }
    Ok(Some(stored))
}

/// The p-curve of a circle or ellipse on a plane, and how far in space it is
/// from the curve: the most at its ends and where the curve turns in height
/// over the plane.
fn pcurve_on_plane(
    surface: &(dyn Surface + Send + Sync),
    curve: &SharedCurve,
    names: [EntityRef; 2],
    tolerance: Tolerance,
) -> Result<(SharedPcurve, f64), SplitFaceError> {
    let unsupported = || SplitFaceError::UnsupportedCurve { faces: names };
    let plane = surface.as_any().downcast_ref::<Plane>();
    let normal = plane.ok_or_else(unsupported)?.frame().z_axis();
    let any = curve.as_any();
    let [x, y] = if let Some(circle) = any.downcast_ref::<Circle>() {
        let frame = circle.frame();
        [frame.x_axis(), frame.y_axis()].map(|axis| axis * circle.radius())
    } else {
        let ellipse = any.downcast_ref::<Ellipse>().ok_or_else(unsupported)?;
        let frame = ellipse.frame();
        [
            frame.x_axis() * ellipse.x_radius(),
            frame.y_axis() * ellipse.y_radius(),
        ]
    };
    let pcurve = closed_form_pcurve(curve.as_ref(), surface, tolerance).ok_or_else(unsupported)?;
    // The height over the plane is a sinusoid of the parameter.
    let domain = curve.domain();
    let turns = y.dot(normal).atan2(x.dot(normal));
    let turns = (-2..=4).map(|k| turns + f64::from(k) * PI);
    let turns = turns.filter(|&t| domain.start() < t && t < domain.end());
    let mut off: f64 = 0.0;
    for t in [domain.start(), domain.end()].into_iter().chain(turns) {
        let at = pcurve.evaluate(t)?;
        off = off.max((surface.evaluate(at.u, at.v)? - curve.evaluate(t)?).length());
    }
    Ok((pcurve, off))
}

/// The halfedge that runs along the curve of the piece of the edge `id` between
/// the two new vertices, and their places in the order it runs. Two pieces of a
/// curved edge can have the same ends: that one is taken whose domain has
/// `middle` strictly inside it.
fn piece(
    cut: &SplitEdges,
    id: StableId,
    ends: [usize; 2],
    middle: Option<f64>,
) -> Result<(Handle<HalfEdge>, [usize; 2]), TopologyError> {
    let body = &cut.body;
    let [a, b] = ends.map(|end| cut.vertices[end]);
    for (handle, edge) in body.edges().iter() {
        let of = Entity::Edge(handle);
        if body.edges().id(handle)? != id && !body.parents(of)?.contains(&id) {
            continue;
        }
        let domain = edge.curve().domain();
        if middle.is_some_and(|t| t <= domain.start() || domain.end() <= t) {
            continue;
        }
        let first = body.halfedges().get(edge.halfedge())?;
        let from = Some(first.origin());
        let to = Some(body.halfedges().get(first.twin())?.origin());
        if [from, to] == [a, b] {
            return Ok((edge.halfedge(), ends));
        }
        if [from, to] == [b, a] {
            return Ok((edge.halfedge(), [ends[1], ends[0]]));
        }
    }
    Err(TopologyError::StaleHandle)
}

/// The places on a plane or a cylinder nearest to the two ends of a straight
/// `curve`. On a cylinder the curve is a ruling, inside the face, so both places
/// are on the turn that the face has.
fn places_on(
    surface: &(dyn Surface + Send + Sync),
    curve: &SharedCurve,
    names: [EntityRef; 2],
    tolerance: Tolerance,
) -> Result<[Point2; 2], SplitFaceError> {
    let domain = curve.domain();
    let at = [
        curve.evaluate(domain.start())?,
        curve.evaluate(domain.end())?,
    ];
    let unsupported = |_| SplitFaceError::UnsupportedCurve { faces: names };
    let near = [
        foot(surface, at[0], tolerance).map_err(unsupported)?,
        foot(surface, at[1], tolerance).map_err(unsupported)?,
    ];
    Ok(near.map(|near| Point2::new(near.u, near.v)))
}

/// The straight p-curve on a plane or a cylinder through `places` at the two
/// ends of a straight `curve`, and how far in space it is from the curve there.
fn line_through(
    surface: &dyn Surface,
    places: [Point2; 2],
    curve: &SharedCurve,
    names: [EntityRef; 2],
) -> Result<(SharedPcurve, f64), SplitFaceError> {
    let domain = curve.domain();
    let ends = [domain.start(), domain.end()];
    let at = [curve.evaluate(ends[0])?, curve.evaluate(ends[1])?];
    // A line through two places on the edge of the domain can round to just
    // outside it, so the places are drawn in by what it can be rounded by.
    let reach = places.iter().flat_map(|p| [p.u.abs(), p.v.abs()]);
    let reach = reach.chain(ends.map(f64::abs)).fold(1.0, f64::max);
    let mut pad = 0.0;
    for _ in 0..8 {
        let within = |x: f64, on: ParameterRange| x.max(on.start() + pad).min(on.end() - pad);
        let [from, to] = places.map(|p| {
            let u = within(p.u, surface.u_domain());
            Point2::new(u, within(p.v, surface.v_domain()))
        });
        let run = ends[1] - ends[0];
        let velocity = Vector2::new((to.u - from.u) / run, (to.v - from.v) / run);
        let origin = Point2::new(from.u - velocity.u * ends[0], from.v - velocity.v * ends[0]);
        let line = Line2::new(origin, velocity, domain)?;
        let drawn = [line.evaluate(ends[0])?, line.evaluate(ends[1])?];
        let inside = drawn.iter().all(|d| {
            surface.u_domain().check(d.u).is_ok() && surface.v_domain().check(d.v).is_ok()
        });
        if inside {
            let gap = |i: usize| -> Result<f64, geometry::GeometryError> {
                Ok((surface.evaluate(drawn[i].u, drawn[i].v)? - at[i]).length())
            };
            return Ok((Arc::new(line), gap(0)?.max(gap(1)?)));
        }
        pad = (2.0 * pad).max(4.0 * f64::EPSILON * reach);
    }
    Err(SplitFaceError::OffPatch {
        faces: names,
        at: at[0],
    })
}

/// The shapes of an arc on its range, on the turn of a cylinder that its face
/// has, and how far the surfaces at the p-curves can be from the curve.
fn shapes_of(
    arc: &NewArc,
    names: [EntityRef; 2],
    surfaces: [&dyn Surface; 2],
    tolerance: Tolerance,
) -> Result<(Shapes, f64), SplitFaceError> {
    let whole = &arc.curve;
    let domain = whole.curve.domain();
    let (mut from, mut to) = (arc.from, arc.to);
    let slack = AT_END * f64::EPSILON * domain.end().abs().max(1.0);
    if whole.closed && from >= domain.end() - slack {
        from = domain.start();
        to = (to - domain.length()).min(domain.end());
    } else if to <= domain.end() + slack {
        to = to.min(domain.end());
    } else {
        // As a join moves the knots of the part past the end, to the last bit.
        let later = domain.start() + (to - domain.end());
        to = domain.end() + (later - domain.start());
    }
    let range = ParameterRange::new(from, to)?;
    let (mut shapes, gap) = if to <= domain.end() {
        let whole = Shapes {
            curve: whole.curve.clone(),
            pcurves: [whole.pcurve_first.clone(), whole.pcurve_second.clone()],
        };
        (whole.restricted(range, tolerance)?, 0.0)
    } else {
        run_on(whole, range, surfaces, tolerance)?
            .ok_or(SplitFaceError::UnsupportedCurve { faces: names })?
    };
    let middle = from + 0.5 * (to - from);
    for (pcurve, surface) in shapes.pcurves.iter_mut().zip(surfaces) {
        let Some(cylinder) = surface.as_any().downcast_ref::<Cylinder>() else {
            continue;
        };
        let turn = cylinder.u_domain();
        let centre = turn.start() + 0.5 * turn.length();
        let turns = ((centre - pcurve.evaluate(middle)?.u) / TAU).round();
        if turns != 0.0 {
            *pcurve = shifted(pcurve.as_ref(), turns * TAU)?
                .ok_or(SplitFaceError::UnsupportedCurve { faces: names })?;
        }
    }
    Ok((shapes, whole.error + gap))
}

/// `shapes`, drawn in at each end by the least that puts both p-curves inside
/// the domains of their surfaces there: a rounding, or what a fit or a vertex
/// is off by, and strictly less than the tolerance in space.
fn held(
    shapes: Shapes,
    names: [EntityRef; 2],
    surfaces: [&dyn Surface; 2],
    tolerance: Tolerance,
) -> Result<Shapes, SplitFaceError> {
    let domain = shapes.curve.domain();
    let ends = [domain.start(), domain.end()];
    let mut to = ends;
    for (end, towards) in [(0, 1.0), (1, -1.0)] {
        to[end] = shapes
            .inside_from(surfaces, ends[end], towards)?
            .filter(|&t| shapes.moves_under(ends[end], t, tolerance))
            .ok_or(SplitFaceError::OffPatch {
                faces: names,
                at: shapes.curve.evaluate(ends[end])?,
            })?;
    }
    let part = shapes.restricted(ParameterRange::new(to[0], to[1])?, tolerance)?;
    for t in to {
        // The last point of a part of a spline is worked out anew.
        if part.outside(surfaces, t)? {
            let at = shapes.curve.evaluate(t)?;
            return Err(SplitFaceError::OffPatch { faces: names, at });
        }
    }
    Ok(part)
}

/// The least step along a curve that is sure to change its parameter.
fn least_step(domain: ParameterRange) -> f64 {
    f64::EPSILON * domain.start().abs().max(domain.end().abs()).max(1.0)
}

fn near(a: Point3, b: Point3, tolerance: Tolerance) -> bool {
    coincident([a.x, a.y, a.z], [b.x, b.y, b.z], tolerance) == Some(true)
}

/// A closed curve and its p-curves on `range`, which runs past the end of the
/// domain, and the gap in millimetres that joining a p-curve closed. `None` for
/// a curve that this cannot do.
fn run_on(
    whole: &IntersectionCurve,
    range: ParameterRange,
    surfaces: [&dyn Surface; 2],
    tolerance: Tolerance,
) -> Result<Option<(Shapes, f64)>, SplitFaceError> {
    let any = whole.curve.as_any();
    let mut worst: f64 = 0.0;
    let curve: SharedCurve = if let Some(c) = any.downcast_ref::<Circle>() {
        Arc::new(Circle::new(*c.frame(), c.radius(), range, tolerance)?)
    } else if let Some(e) = any.downcast_ref::<Ellipse>() {
        let (x, y) = (e.x_radius(), e.y_radius());
        Arc::new(Ellipse::new(*e.frame(), x, y, range, tolerance)?)
    } else if let Some(spline) = any.downcast_ref::<NurbsCurve>().filter(|_| whole.closed) {
        let Some((joined, gap)) = curve_across_end(spline, range, tolerance)? else {
            return Ok(None);
        };
        worst = gap;
        Arc::new(joined)
    } else {
        return Ok(None);
    };
    let mut longer = |pcurve: &SharedPcurve, surface| -> Result<_, SplitFaceError> {
        let any = pcurve.as_any();
        let made: SharedPcurve = if let Some(l) = any.downcast_ref::<Line2>() {
            Arc::new(Line2::new(l.origin(), l.velocity(), range)?)
        } else if let Some(c) = any.downcast_ref::<Circle2>() {
            Arc::new(Circle2::new(c.centre(), c.start(), c.winding(), range)?)
        } else if let Some(e) = any.downcast_ref::<Ellipse2>() {
            let (start, quarter) = (e.start(), e.quarter());
            Arc::new(Ellipse2::new(e.centre(), start, quarter, range, tolerance)?)
        } else if let Some(spline) = any.downcast_ref::<NurbsCurve2>() {
            let Some((joined, gap)) = across_end(spline, range, surface)? else {
                return Ok(None);
            };
            worst = worst.max(gap);
            Arc::new(joined)
        } else {
            return Ok(None);
        };
        Ok(Some(made))
    };
    let first = longer(&whole.pcurve_first, surfaces[0])?;
    let second = longer(&whole.pcurve_second, surfaces[1])?;
    let (Some(first), Some(second)) = (first, second) else {
        return Ok(None);
    };
    if worst >= tolerance.linear() {
        return Ok(None);
    }
    let pcurves = [first, second];
    Ok(Some((Shapes { curve, pcurves }, worst)))
}

/// Where the part of a closed spline past the end of its domain ends, for a range that
/// ends at `end`: a turn back from there, or at the knot just before that if a join would
/// move the two to one place. The parameters past the end are further apart, so a knot can
/// be a rounding from an end that is meant to be at it.
fn end_past_turn(knots: &[f64], domain: ParameterRange, end: f64) -> f64 {
    let later = domain.start() + (end - domain.end());
    // As a join moves them.
    let moved = |t: f64| domain.end() + (t - domain.start());
    let same = |&t: &f64| t < later && moved(t) >= moved(later);
    knots.iter().copied().find(same).unwrap_or(later)
}

/// As [`across_end`], for the curve in space: the parts may be strictly
/// closer than the tolerance, and no further.
fn curve_across_end(
    spline: &NurbsCurve,
    range: ParameterRange,
    tolerance: Tolerance,
) -> Result<Option<(NurbsCurve, f64)>, SplitFaceError> {
    let domain = spline.domain();
    if (domain.length() - TAU).abs() > TURN_SLACK {
        return Ok(None);
    }
    let later = end_past_turn(spline.knots().as_slice(), domain, range.end());
    let before = spline.restrict(ParameterRange::new(range.start(), domain.end())?)?;
    let after = spline.restrict(ParameterRange::new(domain.start(), later)?)?;
    let end = before.control_points()[before.control_points().len() - 1];
    let gap = (after.control_points()[0] - end).length();
    if gap >= tolerance.linear() {
        return Ok(None);
    }
    let joined = before.join(&after, tolerance)?;
    Ok((joined.domain() == range).then_some((joined, gap)))
}

/// The part of a closed spline from `range`'s start to the end of its domain,
/// joined to the part from its start on, and the gap in millimetres between
/// the two. On a cylinder the second part is a turn on from the first.
fn across_end(
    spline: &NurbsCurve2,
    range: ParameterRange,
    surface: &dyn Surface,
) -> Result<Option<(NurbsCurve2, f64)>, SplitFaceError> {
    let domain = spline.domain();
    if (domain.length() - TAU).abs() > TURN_SLACK {
        return Ok(None);
    }
    let later = end_past_turn(spline.knots().as_slice(), domain, range.end());
    let before = spline.restrict(ParameterRange::new(range.start(), domain.end())?)?;
    let after = spline.restrict(ParameterRange::new(domain.start(), later)?)?;
    let end = before.control_points()[before.control_points().len() - 1];
    let start = after.control_points()[0];
    let radius = surface
        .as_any()
        .downcast_ref::<Cylinder>()
        .map(Cylinder::radius);
    let turn = radius.map_or(0.0, |_| ((end.u - start.u) / TAU).round() * TAU);
    let gap = (radius.unwrap_or(1.0) * (end.u - start.u - turn)).hypot(end.v - start.v);
    let rest = after.control_points()[1..].iter();
    let points = [end].into_iter();
    let points = points.chain(rest.map(|p| Point2::new(p.u + turn, p.v)));
    let (knots, weights) = (after.knots().clone(), after.weights().to_vec());
    let joined = before.join(&NurbsCurve2::new(knots, points.collect(), weights)?)?;
    // The knots were moved with a rounding, and the curve has `range`.
    Ok((joined.domain() == range).then_some((joined, gap)))
}

/// `pcurve` moved by `by` along `u`, or `None` for one that this cannot move.
fn shifted(pcurve: &dyn Curve2, by: f64) -> Result<Option<SharedPcurve>, SplitFaceError> {
    let any = pcurve.as_any();
    let moved = |p: Point2| Point2::new(p.u + by, p.v);
    Ok(if let Some(line) = any.downcast_ref::<Line2>() {
        let line = Line2::new(moved(line.origin()), line.velocity(), line.domain())?;
        Some(Arc::new(line))
    } else if let Some(spline) = any.downcast_ref::<NurbsCurve2>() {
        let points = spline.control_points().iter().map(|&p| moved(p)).collect();
        let (knots, weights) = (spline.knots().clone(), spline.weights().to_vec());
        Some(Arc::new(NurbsCurve2::new(knots, points, weights)?))
    } else {
        None
    })
}

#[cfg(test)]
mod tests;
