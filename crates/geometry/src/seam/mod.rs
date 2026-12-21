//! Where a face lies round a periodic surface: the turn each p-curve is in.
//!
//! A p-curve on a cylinder, cone, sphere or torus has `u` (and on a torus
//! `v`), the angle about an axis, known only to a whole number of turns.
//! [`place_loops`] picks the turns, so that each loop is continuous, its holes
//! lie beside its outer loop, and a face that goes right round gets exactly
//! one turn, and returns the range of `u` and `v` the face covers. Phase 4's caps
//! and the booleans share it.

use crate::pcurve::{ANGLE_GRID, on_angle_grid};
use crate::{
    Cone, Curve2, Cylinder, GeometryError, Line2, ParameterRange, Point2, Sphere, Surface, Torus,
    Vector2,
};
use numeric::Tolerance;
use std::f64::consts::{PI, TAU};
use std::fmt;

/// The range of each coordinate that a placed face covers, not widened.
///
/// A range is `(low, high)`, and may be a single value (`low == high`): a
/// hemisphere whose only loop is its equator covers no width in `v`, so the
/// pairs are not [`ParameterRange`]s, which are never empty.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FaceExtent {
    /// The range of `u`, `(low, high)`.
    pub u: (f64, f64),
    /// The range of `v`, `(low, high)`.
    pub v: (f64, f64),
}

impl FaceExtent {
    /// The extent with `u` over `u` and `v` over `v`, each `(low, high)`.
    pub fn new(u: (f64, f64), v: (f64, f64)) -> Self {
        Self { u, v }
    }
}

/// A p-curve of one halfedge of a loop.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct LoopPcurve {
    /// The edge's p-curve, with the edge's parameter.
    pub pcurve: Line2,
    /// Whether the halfedge runs with the parameter (`true`) or against it.
    pub forwards: bool,
}

impl LoopPcurve {
    /// The halfedge that runs `pcurve` with its parameter if `forwards`, and
    /// against it if not.
    pub fn new(pcurve: Line2, forwards: bool) -> Self {
        Self { pcurve, forwards }
    }
}

/// Why [`place_loops`] placed nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SeamError {
    /// The surface has no periodic direction that `place_loops` knows.
    NotPeriodic,
    /// No loop has a p-curve, so where the face lies round the surface is
    /// unknown. Lone points do not say.
    NoEdges,
    /// [`NonFinitePoint`](GeometryError::NonFinitePoint) for a lone point
    /// that is not finite,
    /// [`ExtentBelowTolerance`](GeometryError::ExtentBelowTolerance) for a
    /// face whose largest distance from the axis is at most the linear
    /// tolerance, or a [`Line2`] that could not be rebuilt.
    Geometry(GeometryError),
}

impl From<GeometryError> for SeamError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}

impl fmt::Display for SeamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPeriodic => write!(f, "the surface has no periodic direction to place"),
            Self::NoEdges => write!(f, "the face has no edges to place round the surface"),
            Self::Geometry(error) => write!(f, "the face could not be placed: {error}"),
        }
    }
}

impl std::error::Error for SeamError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Geometry(error) => Some(error),
            _ => None,
        }
    }
}

/// Moves the p-curves and lone points of a face round `surface` by whole
/// turns, and returns the range each coordinate covers, as a [`FaceExtent`],
/// not widened.
///
/// `loops` are the face's loops, the first its outer loop and the rest its
/// holes, each a list of halfedge p-curves in order. `points` are the lone
/// vertices (a loop of one vertex), as `(u, v)` in any turn. The surface's
/// domains are not read. The surface is found by downcasting
/// [`Surface::as_any`], as [`closed_form_pcurve`](crate::closed_form_pcurve)
/// does. Each periodic direction has a `slack`, the angle whose arc is the
/// linear tolerance at the largest distance from the axis that the face
/// reaches:
///
/// | Surface | Periodic | `slack` |
/// |---|---|---|
/// | [`Cylinder`] | `u` | `linear / radius` |
/// | [`Cone`] | `u` | `linear / rmax`, `rmax` the largest `radius + v * tan(half_angle)` |
/// | [`Sphere`] | `u` | `linear / rmax`, `rmax` the largest `radius * cos(v)` |
/// | [`Torus`] | `u` | `linear / rmax`, `rmax` the largest `major + minor * cos(v)` |
/// | [`Torus`] | `v` | `linear / minor_radius` |
///
/// `rmax` is taken over every p-curve end and every point, and, where `v` of a
/// p-curve passes a multiple of a turn, over the peak of the sphere's or the
/// torus's `cos(v)` inside it: a p-curve from `v = -0.5` to `0.5` reaches
/// `radius`, which neither end does. An `rmax` that is at most the linear
/// tolerance is
/// [`ExtentBelowTolerance`](GeometryError::ExtentBelowTolerance). Any other
/// surface is [`NotPeriodic`](SeamError::NotPeriodic).
///
/// Each periodic direction is placed on its own coordinate:
///
/// 1. Each loop is walked p-curve by p-curve. A p-curve moves by the whole
///    turns that bring its start nearest the previous one's end; the first of
///    a loop is first reduced to `(-π, π]` from its own start. Then, if the
///    rest is under `slack` (strictly), the two are made to meet: a line of
///    constant coordinate is set exactly to the target, any other is moved by
///    the rest on the angle grid (`2^-47`).
/// 2. Each loop after the first is moved by whole turns so that its lowest
///    coordinate lies in `[L, L + 2π)`, `L` the lowest of the loops before.
/// 3. Each point is moved the same way, to `[L, L + 2π)`.
/// 4. If the range is a turn to within `slack` (strictly, either side), it
///    is made exactly one turn, from a point on the grid: p-curves that end
///    past it are moved back, and so is a point past it (by one turn, to
///    below `L`), if every p-curve and point then fits. If one
///    does not, those moves are undone and the range is as found. A range
///    that is at least `slack` past a turn is left for the surface to refuse.
///
/// A coordinate that is not periodic is only bounded.
///
/// Errors, in this order: `NotPeriodic`, `NoEdges`,
/// [`NonFinitePoint`](GeometryError::NonFinitePoint) for a lone point with a
/// NaN or infinite coordinate, the extent above, then a `Line2` that could
/// not be rebuilt. On an error nothing is moved.
///
/// The p-curves are moved in place, rather than their offsets returned,
/// since setting a line of constant `u` exactly to its target is not a
/// translation by an `f64`.
pub fn place_loops(
    surface: &dyn Surface,
    loops: &mut [Vec<LoopPcurve>],
    points: &mut [Point2],
    tolerance: Tolerance,
) -> Result<FaceExtent, SeamError> {
    let any = surface.as_any();
    let cylinder = any.downcast_ref::<Cylinder>();
    let cone = any.downcast_ref::<Cone>();
    let sphere = any.downcast_ref::<Sphere>();
    let torus = any.downcast_ref::<Torus>();
    if cylinder.is_none() && cone.is_none() && sphere.is_none() && torus.is_none() {
        return Err(SeamError::NotPeriodic);
    }
    if loops.iter().all(Vec::is_empty) {
        return Err(SeamError::NoEdges);
    }
    // A `Line2` is finite by construction; a lone point need not be, and
    // `min`, `max` and `ceil` would pass a NaN or an infinity over.
    if points.iter().any(|p| !(p.u.is_finite() && p.v.is_finite())) {
        return Err(GeometryError::NonFinitePoint.into());
    }
    let linear = tolerance.linear();
    let reach = |at: &dyn Fn(f64) -> f64, peak: Option<f64>| {
        let rmax = largest(loops, points, at, peak);
        if rmax <= linear {
            return Err(GeometryError::ExtentBelowTolerance { extent: rmax });
        }
        Ok(Some(linear / rmax))
    };
    let slack = if let Some(cylinder) = cylinder {
        [Some(linear / cylinder.radius()), None]
    } else if let Some(cone) = cone {
        let slope = cone.half_angle().tan();
        [reach(&|v| cone.radius() + v * slope, None)?, None]
    } else if let Some(sphere) = sphere {
        let r = sphere.radius();
        [reach(&|v| r * v.cos(), Some(r))?, None]
    } else if let Some(torus) = torus {
        let (major, minor) = (torus.major_radius(), torus.minor_radius());
        let u = reach(&|v| major + minor * v.cos(), Some(major + minor))?;
        [u, Some(linear / minor)]
    } else {
        return Err(SeamError::NotPeriodic);
    };
    place(loops, points, slack)
}

/// The largest `distance(v)` over the `v` of every point and every p-curve
/// end. Where a p-curve's `v` passes a multiple of a turn, `peak`, the
/// distance there, is included too.
fn largest(
    loops: &[Vec<LoopPcurve>],
    points: &[Point2],
    distance: &dyn Fn(f64) -> f64,
    peak: Option<f64>,
) -> f64 {
    let mut largest = f64::NEG_INFINITY;
    for p in points {
        largest = largest.max(distance(p.v));
    }
    for l in loops.iter().flatten() {
        let (o, w, d) = (l.pcurve.origin(), l.pcurve.velocity(), l.pcurve.domain());
        let (a, b) = (o.v + w.v * d.start(), o.v + w.v * d.end());
        largest = largest.max(distance(a)).max(distance(b));
        let (low, high) = (a.min(b), a.max(b));
        if let Some(peak) = peak
            && (low / TAU).ceil() * TAU <= high
        {
            largest = largest.max(peak);
        }
    }
    largest
}

/// One p-curve being placed: `origin + velocity * t` over the domain.
#[derive(Clone, Copy)]
struct Work {
    origin: [f64; 2],
    velocity: [f64; 2],
    domain: ParameterRange,
    forwards: bool,
}

impl Work {
    fn new(l: &LoopPcurve) -> Self {
        let (o, w) = (l.pcurve.origin(), l.pcurve.velocity());
        Self {
            origin: [o.u, o.v],
            velocity: [w.u, w.v],
            domain: l.pcurve.domain(),
            forwards: l.forwards,
        }
    }

    /// Where the p-curve starts and ends in direction `d`, in the direction
    /// the halfedge runs, as `Line2::evaluate` works it out.
    fn ends(&self, d: usize) -> (f64, f64) {
        let at = |t: f64| self.origin[d] + self.velocity[d] * t;
        let (a, b) = (at(self.domain.start()), at(self.domain.end()));
        if self.forwards { (a, b) } else { (b, a) }
    }

    fn span(&self, d: usize) -> (f64, f64) {
        let (a, b) = self.ends(d);
        (a.min(b), a.max(b))
    }

    fn turn(&mut self, d: usize, turns: f64) {
        if turns != 0.0 {
            self.origin[d] += turns * TAU;
        }
    }
}

/// Grows `range` to hold `x`.
fn include(range: &mut Option<(f64, f64)>, x: f64) {
    *range = Some(match *range {
        None => (x, x),
        Some((a, b)) => (a.min(x), b.max(x)),
    });
}

/// The core of [`place_loops`], with each direction's `slack` given:
/// `None` where it is not periodic.
fn place(
    loops: &mut [Vec<LoopPcurve>],
    points: &mut [Point2],
    slack: [Option<f64>; 2],
) -> Result<FaceExtent, SeamError> {
    if loops.iter().all(Vec::is_empty) {
        return Err(SeamError::NoEdges);
    }
    let mut work: Vec<Vec<Work>> = loops
        .iter()
        .map(|l| l.iter().map(Work::new).collect())
        .collect();
    let mut at: Vec<[f64; 2]> = points.iter().map(|p| [p.u, p.v]).collect();
    let u = place_direction(&mut work, &mut at, 0, slack[0]);
    let v = place_direction(&mut work, &mut at, 1, slack[1]);
    // Rebuild everything before changing anything.
    let mut rebuilt = Vec::with_capacity(work.len());
    for (before, after) in loops.iter().zip(&work) {
        let mut line = Vec::with_capacity(after.len());
        for (b, w) in before.iter().zip(after) {
            line.push(LoopPcurve {
                pcurve: Line2::new(
                    Point2::new(w.origin[0], w.origin[1]),
                    Vector2::new(w.velocity[0], w.velocity[1]),
                    w.domain,
                )?,
                forwards: b.forwards,
            });
        }
        rebuilt.push(line);
    }
    for (slot, line) in loops.iter_mut().zip(rebuilt) {
        *slot = line;
    }
    for (p, q) in points.iter_mut().zip(&at) {
        *p = Point2::new(q[0], q[1]);
    }
    Ok(FaceExtent::new(u, v))
}

/// Places coordinate `d` alone, and returns the range it covers.
fn place_direction(
    loops: &mut [Vec<Work>],
    points: &mut [[f64; 2]],
    d: usize,
    slack: Option<f64>,
) -> (f64, f64) {
    let mut range: Option<(f64, f64)> = None;
    let Some(slack) = slack else {
        for w in loops.iter().flatten() {
            let (a, b) = w.span(d);
            include(&mut range, a);
            include(&mut range, b);
        }
        for p in points.iter() {
            include(&mut range, p[d]);
        }
        return range.unwrap_or((0.0, 0.0));
    };

    for halfedges in loops.iter_mut() {
        let mut here: Option<(f64, f64)> = None;
        let mut last_end: Option<f64> = None;
        for w in halfedges.iter_mut() {
            let (start, _) = w.ends(d);
            // The first p-curve of a loop is put in `(-π, π]`. Just above
            // `-π`, `start - PI` rounds to a whole turn, and the turn taken
            // off would put the start past `π`: it stays.
            let target = last_end.unwrap_or_else(|| {
                let target = start - ((start - PI) / TAU).ceil() * TAU;
                if target > PI { target - TAU } else { target }
            });
            w.turn(d, ((target - start) / TAU).round());
            if last_end.is_some() {
                let rest = target - w.ends(d).0;
                if rest.abs() < slack {
                    if w.velocity[d] == 0.0 {
                        w.origin[d] = target;
                    } else {
                        w.origin[d] += on_angle_grid(rest);
                    }
                }
            }
            let (a, b) = w.ends(d);
            include(&mut here, a);
            include(&mut here, b);
            last_end = Some(b);
        }
        let Some((low, high)) = here else { continue };
        // A hole starts within a turn of the lowest of the loops before it.
        let (low, high) = match range {
            Some((lowest, _)) => {
                let turns = ((lowest - low) / TAU).ceil();
                for w in halfedges.iter_mut() {
                    w.turn(d, turns);
                }
                let mut moved = None;
                for w in halfedges.iter() {
                    let (a, b) = w.span(d);
                    include(&mut moved, a);
                    include(&mut moved, b);
                }
                moved.unwrap_or((low, high))
            }
            None => (low, high),
        };
        include(&mut range, low);
        include(&mut range, high);
    }

    let Some((lowest, _)) = range else {
        return (0.0, 0.0);
    };
    for p in points.iter_mut() {
        let turns = ((lowest - p[d]) / TAU).ceil();
        if turns != 0.0 {
            p[d] += turns * TAU;
        }
        include(&mut range, p[d]);
    }
    let (low, high) = range.unwrap_or((lowest, lowest));
    if (high - (low + TAU)).abs() < slack {
        // On the grid, `start + TAU` is exact, so the range is exactly one
        // turn and a circle's p-curve, which spans exactly `TAU`, fits it.
        let start = (low / ANGLE_GRID).floor() * ANGLE_GRID;
        if fit_turn(loops, points, d, start) {
            return (start, start + TAU);
        }
    }
    (low, high)
}

/// Moves each p-curve that ends past `start + TAU` back: a line of constant
/// coordinate to it, any other by an exact multiple of the [`ANGLE_GRID`]. A
/// point past it, which the point step left within a turn of the lowest end of
/// the face, is moved back by one turn. If every p-curve and point then lies in
/// the turn, `true`; otherwise the moves are undone.
fn fit_turn(loops: &mut [Vec<Work>], points: &mut [[f64; 2]], d: usize, start: f64) -> bool {
    let end = start + TAU;
    let before: Vec<Vec<f64>> = loops
        .iter()
        .map(|l| l.iter().map(|w| w.origin[d]).collect())
        .collect();
    let kept: Vec<f64> = points.iter().map(|p| p[d]).collect();
    for p in points.iter_mut().filter(|p| p[d] > end) {
        p[d] -= TAU;
    }
    let mut fits = points.iter().all(|p| start <= p[d] && p[d] <= end);
    for w in loops.iter_mut().flatten() {
        let (_, high) = w.span(d);
        if high > end {
            if w.velocity[d] == 0.0 {
                w.origin[d] = end;
            } else {
                w.origin[d] += on_angle_grid(end - high);
            }
        }
        let (low, high) = w.span(d);
        fits &= start <= low && high <= end;
    }
    if !fits {
        for (halfedges, origins) in loops.iter_mut().zip(&before) {
            for (w, &o) in halfedges.iter_mut().zip(origins) {
                w.origin[d] = o;
            }
        }
        for (p, &u) in points.iter_mut().zip(&kept) {
            p[d] = u;
        }
    }
    fits
}

#[cfg(test)]
mod tests;
