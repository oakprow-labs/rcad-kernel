//! Measures a body from its own p-curves and surfaces, as an oracle for the
//! measures of `topology`. It shares no code with them, and uses shape
//! evaluation only: nothing from `intersect` or `kernel`.
//!
//! The integral of a function over a face is turned into one round its loops by
//! Green's theorem. With `F(u, v)` the integral of the function along `u` from
//! the start of the surface's domain,
//!
//! ```text
//! ∬ f du dv  =  ∮ F dv
//! ```
//!
//! about the loops, which wind anticlockwise in (u, v) about the region. A loop
//! whose p-curves do not meet is closed by the straight segment from each
//! one's end to the next one's start, less a whole turn of a surface that
//! closes on itself. Volume
//! is the flux of `(p - r) / 3` out of the faces, with `r` a vertex, and the
//! solid angle seen from `x` is the flux of `(p - x) / |p - x|³`: 4π for a point
//! inside, 0 outside, and for a point on a flat face of the boundary the part of
//! the full sphere that the solid covers about it, so 2π on a face and π on the
//! edge of a box. [`contains`] is `solid_angle > 2π`, and says nothing reliable
//! about a point on the boundary.
//!
//! Near a point of the surface the field of a solid angle has a sharp peak, of
//! width the point's distance `d` from the surface. For a face whose nearest
//! point `c` to `x` is within a quarter of the surface's size, the primitive of
//! Green's theorem is taken along rays from `c` instead of along `u`:
//!
//! ```text
//! ∬ f du dv  =  ∮ H · ((p - c) × dp),   H = ∫₀¹ f(c + s (p - c)) s ds
//! ```
//!
//! which holds for any loops and any `c` in the domain. In `H` the substitution
//! `s = (d / chord) tan(angle)`, with `chord` the length from `S(c)` to `S(p)`,
//! turns the peak into a smooth integrand, as the radial maps of Duffy's
//! quadrature for a vertex singularity do (SIAM J. Numer. Anal. 19(6), 1982,
//! 1260-1262). It is used up to `s = 4 d / chord`, where the surface may bend
//! away from its tangent plane; beyond that `s` is integrated as it is.
//!
//! Every integral is adaptive Gauss-Legendre with five points, asked for a
//! relative error of about `1e-10`, which a spline with many knots can miss
//! (docs/enhancements.md). Where the integrand is linear the result is the
//! midpoint rule, which is exact for it, and so exact in floating point for a
//! box with integer corners. That it is linear is not told from the midpoint
//! rule's own samples, which can all fall on one symmetry of a circle: the
//! Gauss sum of the first pieces, at points that are no simple fractions of the
//! range, has to agree with it to within rounding.
//!
//! A position carries the rounding of its coordinates, and where an integrand
//! cancels, as the flux of a field that lies in a surface, or where a body is
//! thin and far from the origin, that rounding is more than the error asked
//! for relative to the integral itself. Halving cannot reach less than that
//! rounding, and would run until the budget ends. So no integral is asked for
//! less than a floor: `|f|` with the normal turned onto each axis, times
//! `coordinate_noise`. The field of a solid angle has no bound at its point,
//! which may be on a face, so there the scale is the whole sphere.
//!
//! `coordinate_noise` divides by the size of the whole body, so the floor is
//! made for measures of the whole body. [`face_integral`] of a face that is
//! small beside its body can have a floor under its own rounding, and time out.

use geometry::{Curve2, GeometryError, ParameterRange, Point2, Point3, Surface, Vector3};
use std::cell::{Cell, RefCell};
use std::f64::consts::TAU;
use std::fmt;
use std::time::{Duration, Instant};
use topology::{Body, Face, HalfEdge, Handle, LoopBoundary, TopologyError};

/// Why a body could not be measured.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OracleError {
    /// A handle is not in the body.
    Topology(TopologyError),
    /// A shape could not be evaluated.
    Geometry(GeometryError),
    /// The body has no vertex to measure from.
    Empty,
    /// A derivative that was asked for is missing.
    MissingDerivative,
    /// The integrand is not finite somewhere on the face.
    NotFinite,
    /// The time given ran out before the integral was done.
    TimedOut,
    /// A p-curve leaves its surface's domain by more than rounding.
    OutsideDomain,
    /// The surface has a second place near the point that is a local minimum
    /// of the distance, so that its peak could be missed.
    Ambiguous,
}

impl fmt::Display for OracleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Topology(e) => e.fmt(f),
            Self::Geometry(e) => e.fmt(f),
            Self::Empty => f.write_str("the body has no vertex"),
            Self::MissingDerivative => f.write_str("a derivative is missing"),
            Self::NotFinite => f.write_str("the integrand is not finite"),
            Self::TimedOut => f.write_str("the time given ran out"),
            Self::OutsideDomain => f.write_str("a p-curve is outside its surface's domain"),
            Self::Ambiguous => f.write_str("the surface has several places near the point"),
        }
    }
}

impl std::error::Error for OracleError {}

impl From<TopologyError> for OracleError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for OracleError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

type Result<T> = std::result::Result<T, OracleError>;

/// Points and weights of five-point Gauss-Legendre quadrature on [-1, 1].
const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// Pieces an integral starts from. A full turn of a circle is smooth on each.
const FIRST_PIECES: u32 = 8;
/// How many times a piece may be halved: an integrand with a peak of width
/// `1e-9` of the domain is still met.
const MAX_DEPTH: u32 = 32;
/// The relative error asked of an integral, and of the inner one inside it.
/// `(outer, inner)`. Volume and area ask for the first. A solid angle is
/// compared with 4π and 0, and near the boundary its integrand has a sharp
/// peak, so it asks for less.
type Accuracy = (f64, f64);
const EXACT: Accuracy = (1e-11, 1e-13);
const SOLID_ANGLE: Accuracy = (1e-9, 1e-10);

/// How a set of faces is integrated: to what accuracy, and, for a field with
/// its peak at a point, from where.
#[derive(Clone, Copy)]
struct Rule<'a> {
    accuracy: Accuracy,
    from: Option<Point3>,
    /// The least error any integral is asked for, which [`weighted`] fills in:
    /// see [`rounding_of`].
    least: f64,
    /// Set for the two coarse passes of [`weighted`], the second of which goes
    /// over the places of the first.
    places: Option<&'a Places>,
}

const EXACT_RULE: Rule<'static> = Rule {
    accuracy: EXACT,
    from: None,
    least: 0.0,
    places: None,
};

/// One place of a coarse pass: `(u, v)`, and the point and `S_u × S_v` there.
type Place = ((f64, f64), Point3, Vector3);

/// What the surfaces gave at each place of one coarse pass, in order, for a
/// pass over the same faces to take again.
#[derive(Default)]
struct Places {
    seen: RefCell<Vec<Place>>,
    /// The next one to take again, or `None` while they are being kept.
    next: Cell<Option<usize>>,
}

impl Places {
    /// Goes back to the first, to take them again.
    fn again(&self) {
        self.next.set(Some(0));
    }

    fn at(
        &self,
        uv: (f64, f64),
        evaluate: impl FnOnce() -> Result<(Point3, Vector3)>,
    ) -> Result<(Point3, Vector3)> {
        let Some(next) = self.next.get() else {
            let (point, normal) = evaluate()?;
            self.seen.borrow_mut().push((uv, point, normal));
            return Ok((point, normal));
        };
        self.next.set(Some(next + 1));
        match self.seen.borrow().get(next) {
            Some(&(at, point, normal)) if at == uv => Ok((point, normal)),
            _ => evaluate(),
        }
    }
}

/// The time one measure may take before it fails with
/// [`OracleError::TimedOut`] instead of running on.
pub const BUDGET: Duration = Duration::from_secs(60);

/// How many rules are summed between two readings of the clock, which costs
/// about as much as a rule on a flat face does.
const RULES_PER_LOOK: u32 = 64;

thread_local! {
    static DEADLINE: Cell<Option<Instant>> = const { Cell::new(None) };
    /// The rules still to sum before the clock is read again.
    static UNTIL_LOOK: Cell<u32> = const { Cell::new(0) };
}

/// Runs `work` with `budget` as the time it may take.
fn within<T>(budget: Duration, work: impl FnOnce() -> Result<T>) -> Result<T> {
    let before = DEADLINE.with(|d| d.replace(Instant::now().checked_add(budget)));
    UNTIL_LOOK.set(0);
    let result = work();
    DEADLINE.with(|d| d.set(before));
    UNTIL_LOOK.set(0);
    result
}

fn check_time() -> Result<()> {
    if let Some(left) = UNTIL_LOOK.get().checked_sub(1) {
        UNTIL_LOOK.set(left);
        return Ok(());
    }
    UNTIL_LOOK.set(RULES_PER_LOOK - 1);
    match DEADLINE.with(Cell::get) {
        Some(deadline) if Instant::now() >= deadline => {
            // Look again at the next rule, however this error is taken.
            UNTIL_LOOK.set(0);
            Err(OracleError::TimedOut)
        }
        _ => Ok(()),
    }
}
/// What a face's loops are not asked to resolve below, of their total size.
const FLOOR: f64 = 1e-13;
/// Under this relative difference between two estimates of a piece, halving
/// the piece again only adds noise: a few roundings.
const ROUNDING: f64 = 8.0 * f64::EPSILON;

fn gauss(from: f64, to: f64, f: &mut dyn FnMut(f64) -> Result<f64>) -> Result<(f64, f64)> {
    let half = (to - from) / 2.0;
    let middle = from + half;
    check_time()?;
    let (mut sum, mut absolute) = (0.0, 0.0);
    for (x, w) in GAUSS {
        let y = f(middle + half * x)?;
        if !y.is_finite() {
            return Err(OracleError::NotFinite);
        }
        sum += w * y;
        absolute += w * y.abs();
    }
    Ok((sum * half, absolute * half.abs()))
}

/// The integral of `|f|` over `[from, to]`, coarsely.
fn coarse_size(from: f64, to: f64, f: &mut dyn FnMut(f64) -> Result<f64>) -> Result<f64> {
    let step = (to - from) / f64::from(FIRST_PIECES);
    let mut size = 0.0;
    for i in 0..FIRST_PIECES {
        size += gauss(
            from + step * f64::from(i),
            from + step * f64::from(i + 1),
            f,
        )?
        .1;
    }
    Ok(size)
}

/// The integral over `[from, to]` by the first pieces alone.
fn fixed(from: f64, to: f64, f: &mut dyn FnMut(f64) -> Result<f64>) -> Result<f64> {
    let step = (to - from) / f64::from(FIRST_PIECES);
    let mut sum = 0.0;
    for i in 0..FIRST_PIECES {
        sum += gauss(
            from + step * f64::from(i),
            from + step * f64::from(i + 1),
            f,
        )?
        .0;
    }
    Ok(sum)
}

/// How accurately one integral is done.
#[derive(Clone, Copy)]
struct Tol {
    /// Of the integral of `|f|`.
    relative: f64,
    /// Not more than this, which is what an outer integral can take.
    ceiling: f64,
    /// Not less than this: an integrand that is only the rounding of a larger
    /// sum has no smaller error to reach.
    floor: f64,
    /// The relative difference between two estimates of a piece under which
    /// halving it again only adds noise.
    noise: f64,
    /// Whether an integrand may be taken as linear, and integrated by the
    /// midpoint rule (see [`linear`]). Not near a peak.
    shortcut: bool,
}

/// How far the midpoint rule may be from the Gauss sum of the first pieces,
/// relative to the integral of `|f|`, and still be the result: the rounding of
/// that sum.
const LINEAR: f64 = 64.0 * f64::EPSILON;

/// Whether the midpoint rule's `midpoint` is the integral that the Gauss sum
/// `sum` found, where `size` is the integral of `|f|`, and `floor` is the
/// least error asked for.
fn linear(midpoint: f64, sum: f64, size: f64, floor: f64) -> bool {
    (midpoint - sum).abs() <= (LINEAR * size).max(floor)
}

/// The midpoint rule over `[from, to]`, if the rules over its two halves add up
/// to the same: what a linear integrand gives, and also one whose three samples
/// happen to lie on a line.
fn midpoint_rule(from: f64, to: f64, f: &mut dyn FnMut(f64) -> Result<f64>) -> Result<Option<f64>> {
    let middle = from + (to - from) / 2.0;
    let whole = (to - from) * f(middle)?;
    let halves = (middle - from) * f(from + (middle - from) / 2.0)?
        + (to - middle) * f(middle + (to - middle) / 2.0)?;
    Ok((whole == halves).then_some(whole))
}

/// One integral over `[from, to]`, to `relative` of the integral of `|f|`, but
/// not to more than `ceiling`, which is what an outer integral can take, and not
/// to less than `floor`: an integrand that is only the rounding of a larger sum
/// has no smaller error to reach.
fn integrate(from: f64, to: f64, tol: Tol, f: &mut dyn FnMut(f64) -> Result<f64>) -> Result<f64> {
    if from == to {
        return Ok(0.0);
    }
    let midpoint = if tol.shortcut {
        midpoint_rule(from, to, f)?
    } else {
        None
    };
    let step = (to - from) / f64::from(FIRST_PIECES);
    let mut scale = 0.0;
    let mut cuts = Vec::new();
    for i in 0..FIRST_PIECES {
        let (a, b) = (from + step * f64::from(i), from + step * f64::from(i + 1));
        let (value, size) = gauss(a, b, f)?;
        scale += size;
        cuts.push((a, b, value));
    }
    if let Some(midpoint) = midpoint
        && linear(
            midpoint,
            cuts.iter().map(|&(_, _, value)| value).sum(),
            scale,
            tol.floor,
        )
    {
        return Ok(midpoint);
    }
    let tolerance = (tol.relative * scale).min(tol.ceiling).max(tol.floor);
    let mut total = 0.0;
    for (a, b, whole) in cuts {
        total += refine(
            a,
            b,
            whole,
            tolerance * (b - a) / (to - from),
            tol.noise,
            0,
            f,
        )?;
    }
    Ok(total)
}

/// The integral over `[a, b]`, which is `whole` by one rule, halving it where
/// the halves differ from `whole` by more than `tolerance`.
fn refine(
    a: f64,
    b: f64,
    whole: f64,
    tolerance: f64,
    noise: f64,
    depth: u32,
    f: &mut dyn FnMut(f64) -> Result<f64>,
) -> Result<f64> {
    let middle = a + (b - a) / 2.0;
    let (left, left_size) = gauss(a, middle, f)?;
    let (right, right_size) = gauss(middle, b, f)?;
    let floor = noise * (left_size + right_size);
    if (left + right - whole).abs() <= tolerance.max(floor)
        || depth >= MAX_DEPTH
        || middle == a
        || middle == b
    {
        return Ok(left + right);
    }
    Ok(
        refine(a, middle, left, tolerance / 2.0, noise, depth + 1, f)?
            + refine(middle, b, right, tolerance / 2.0, noise, depth + 1, f)?,
    )
}

/// `x` in `range`, or [`OracleError::OutsideDomain`] if it is out by more than
/// the rounding that the builders leave in the ends of p-curves (see the crate's
/// docs).
fn within_domain(x: f64, range: ParameterRange) -> Result<f64> {
    if (x - clamped(x, range)).abs() > 1e-9 * range.length() {
        return Err(OracleError::OutsideDomain);
    }
    Ok(clamped(x, range))
}

fn clamped(x: f64, range: ParameterRange) -> f64 {
    x.clamp(range.start(), range.end())
}

/// Whether a halfedge runs the way its edge's curve does.
fn runs_with_curve(body: &Body, handle: Handle<HalfEdge>) -> Result<bool> {
    let edge = body.halfedges().get(handle)?.edge();
    Ok(body.edges().get(edge)?.halfedge() == handle)
}

/// The halfedges of each loop of a face, in order.
fn loops_of(body: &Body, face: Handle<Face>) -> Result<Vec<Vec<Handle<HalfEdge>>>> {
    let face = body.faces().get(face)?;
    let mut found = Vec::new();
    for lp in std::iter::once(face.outer_loop()).chain(face.inner_loops().iter().copied()) {
        let LoopBoundary::HalfEdges(first) = body.loops().get(lp)?.boundary() else {
            continue;
        };
        let mut ring = Vec::new();
        let mut at = first;
        loop {
            ring.push(at);
            at = body.halfedges().get(at)?.next();
            if at == first {
                break;
            }
        }
        found.push(ring);
    }
    Ok(found)
}

/// One stretch of the way round a loop.
#[derive(Clone, Copy)]
enum Stretch<'a> {
    /// A p-curve, run forwards (`1.0`) or backwards (`-1.0`).
    Side(f64, &'a dyn Curve2),
    /// From where a p-curve ends straight to where the next one starts, over
    /// `[0, 1]`.
    Across { from: Point2, by: (f64, f64) },
}

impl Stretch<'_> {
    fn way(&self) -> f64 {
        match self {
            Self::Side(way, _) => *way,
            Self::Across { .. } => 1.0,
        }
    }

    fn range(&self) -> (f64, f64) {
        match self {
            Self::Side(_, pcurve) => (pcurve.domain().start(), pcurve.domain().end()),
            Self::Across { .. } => (0.0, 1.0),
        }
    }

    /// The point and the velocity at `t`.
    fn at(&self, t: f64) -> Result<(Point2, f64, f64)> {
        Ok(match *self {
            Self::Side(_, pcurve) => {
                let at = pcurve.derivatives(t, 1)?;
                let velocity = at.get(1).ok_or(OracleError::MissingDerivative)?;
                (at.point(), velocity.u, velocity.v)
            }
            Self::Across { from, by } => {
                let point = Point2::new(from.u + t * by.0, from.v + t * by.1);
                (point, by.0, by.1)
            }
        })
    }
}

/// The length of the turn after which a surface comes back to itself, in `u`
/// and in `v`, or `None` where it does not: where the two ends of the domain
/// are farther apart than a 1024th of the way from one to the middle.
fn turns(surface: &(dyn Surface + Send + Sync)) -> Result<[Option<f64>; 2]> {
    let ranges = [surface.u_domain(), surface.v_domain()];
    let mut found = [None; 2];
    for (k, turn) in found.iter_mut().enumerate() {
        let (round, other) = (ranges[k], ranges[1 - k]);
        let beside = other.start() + other.length() / 2.0;
        let on = |x: f64| {
            let (u, v) = if k == 0 { (x, beside) } else { (beside, x) };
            surface.evaluate(u, v)
        };
        let start = on(round.start())?;
        let apart = (on(round.end())? - start).length();
        let across = (on(round.start() + round.length() / 2.0)? - start).length();
        *turn = (apart <= across / 1024.0).then_some(round.length());
    }
    Ok(found)
}

/// `x`, a turn back inside `range` if it has gone round out of it.
fn back(x: f64, range: ParameterRange, turn: Option<f64>) -> f64 {
    match turn {
        Some(turn) if x > range.end() => x - turn,
        Some(turn) if x < range.start() => x + turn,
        _ => clamped(x, range),
    }
}

/// The ends of a domain and the breaks in it, where the surface may bend, and
/// each of them a turn to either side of a surface that closes on itself.
fn bends(range: ParameterRange, breaks: Vec<f64>, turn: Option<f64>) -> Vec<f64> {
    let turn = turn.unwrap_or(0.0);
    let inside = [range.start(), range.end()].into_iter().chain(breaks);
    let mut found: Vec<f64> = inside.flat_map(|b| [b - turn, b, b + turn]).collect();
    found.sort_by(f64::total_cmp);
    found.dedup();
    found
}

/// Adds a step across, cut where it crosses a bend of the surface, at which
/// the integral along `u` bends.
fn cut_across(
    surface: &(dyn Surface + Send + Sync),
    turn: [Option<f64>; 2],
    from: Point2,
    by: (f64, f64),
    found: &mut Vec<Stretch<'_>>,
) {
    let u = bends(surface.u_domain(), surface.u_breaks(), turn[0]);
    let v = bends(surface.v_domain(), surface.v_breaks(), turn[1]);
    let u = u.into_iter().map(|b| (b - from.u) / by.0);
    let v = v.into_iter().map(|b| (b - from.v) / by.1);
    let mut cuts: Vec<f64> = u.chain(v).filter(|&t| t > 0.0 && t < 1.0).collect();
    cuts.extend([0.0, 1.0]);
    cuts.sort_by(f64::total_cmp);
    for pair in cuts.windows(2) {
        let (a, part) = (pair[0], pair[1] - pair[0]);
        if part > 0.0 {
            found.push(Stretch::Across {
                from: Point2::new(from.u + a * by.0, from.v + a * by.1),
                by: (part * by.0, part * by.1),
            });
        }
    }
}

/// The sides of a face's loops, and the steps across from each to the next.
fn stretches<'a>(
    body: &'a Body,
    face: Handle<Face>,
    turn: [Option<f64>; 2],
) -> Result<Vec<Stretch<'a>>> {
    let surface = body.faces().get(face)?.surface();
    let lengths = [surface.u_domain().length(), surface.v_domain().length()];
    let mut found = Vec::new();
    for ring in loops_of(body, face)? {
        // Where each side starts and ends, the way the loop runs it.
        let mut ends = Vec::new();
        for handle in ring {
            let way = if runs_with_curve(body, handle)? {
                1.0
            } else {
                -1.0
            };
            if let Some(pcurve) = body.halfedges().get(handle)?.pcurve() {
                let domain = pcurve.domain();
                let mut two = [
                    pcurve.evaluate(domain.start())?,
                    pcurve.evaluate(domain.end())?,
                ];
                if way < 0.0 {
                    two.reverse();
                }
                ends.push(two);
                found.push(Stretch::Side(way, pcurve));
            }
        }
        for (i, &[_, from]) in ends.iter().enumerate() {
            let to = ends[(i + 1) % ends.len()][0];
            let mut by = [to.u - from.u, to.v - from.v];
            for k in 0..2 {
                if let Some(turn) = turn[k]
                    && by[k].abs() > lengths[k] / 2.0
                {
                    by[k] -= turn * (by[k] / turn).round();
                }
            }
            if by != [0.0, 0.0] {
                cut_across(surface, turn, from, (by[0], by[1]), &mut found);
            }
        }
    }
    Ok(found)
}

/// The integral over the region of a face, in its own (u, v), of
/// `f(S(u, v), S_u × S_v)`. The second argument is the surface's normal scaled
/// by the area element, whichever way the face's sense says the solid is.
///
/// `f` is also called with a normal of the same length along each axis, to find
/// the rounding that its values carry. A value that is not finite there is left
/// out. A large one raises the least error asked for, so `f` should be no
/// larger there than for the surface's own normal.
///
/// The region is the one the face's loops say: the area is positive for a face
/// whose loops wind the way its [sense](Face::same_sense) says.
pub fn face_integral(
    body: &Body,
    face: Handle<Face>,
    f: &dyn Fn(Point3, Vector3) -> f64,
) -> Result<f64> {
    let sense = if body.faces().get(face)?.same_sense() {
        1.0
    } else {
        -1.0
    };
    within(BUDGET, || weighted(body, &[(face, sense)], f, EXACT_RULE))
}

/// Where on a surface the nearest point to a point is.
struct Foot {
    u: f64,
    v: f64,
    point: Point3,
    distance: f64,
    /// How far the point is from the surface in units of the rounding of a
    /// coordinate: the relative error of the integrand there.
    noise: f64,
}

/// The nearest point of the surface to `from` when it is near compared with the
/// surface's size, from the best of a grid of samples, polished by damped
/// Gauss-Newton steps. `None` when it is not near, or the point is on the
/// surface to within rounding, where the plain rule serves.
fn nearest(surface: &(dyn Surface + Send + Sync), from: &Point3) -> Result<Option<Foot>> {
    const GRID: u32 = 16;
    let (us, vs) = (surface.u_domain(), surface.v_domain());
    let at = |i: u32, range: ParameterRange| {
        range.start() + range.length() * f64::from(i) / f64::from(GRID)
    };
    let side = GRID as usize + 1;
    let mut samples = Vec::with_capacity(side * side);
    let mut best: Option<(usize, f64)> = None;
    for i in 0..=GRID {
        for j in 0..=GRID {
            let p = surface.evaluate(at(i, us), at(j, vs))?;
            let d = (p - *from).length();
            if best.is_none_or(|(_, b)| d < b) {
                best = Some((samples.len(), d));
            }
            samples.push((p, d));
        }
    }
    let Some((first, _)) = best else {
        return Ok(None);
    };
    let origin = samples[first].0;
    let reach = samples
        .iter()
        .fold(0.0_f64, |most, (p, _)| most.max((*p - origin).length()));
    // A second local minimum of the distance, away from the best one and near
    // the point, has a peak of its own that this rule does not take out.
    let distance_at = |i: isize, j: isize| -> Option<f64> {
        let in_range = |k: isize| (0..side as isize).contains(&k);
        (in_range(i) && in_range(j)).then(|| samples[i as usize * side + j as usize].1)
    };
    let (best_i, best_j) = ((first / side) as isize, (first % side) as isize);
    for i in 0..side as isize {
        for j in 0..side as isize {
            let here = samples[i as usize * side + j as usize];
            let is_minimum = (-1..=1)
                .flat_map(|di| (-1..=1).map(move |dj| (di, dj)))
                .filter(|&(di, dj)| (di, dj) != (0, 0))
                .all(|(di, dj)| distance_at(i + di, j + dj).is_none_or(|d| here.1 <= d));
            let apart = (i - best_i).abs() > 1 || (j - best_j).abs() > 1;
            let elsewhere = (here.0 - origin).length() > 1e-9 * reach;
            if is_minimum && apart && elsewhere && here.1 < 0.25 * reach {
                return Err(OracleError::Ambiguous);
            }
        }
    }
    let (mut u, mut v) = (at(best_i as u32, us), at(best_j as u32, vs));
    let mut d = samples[first].1;
    for _ in 0..60 {
        let at_uv = surface.derivatives(u, v, 1)?;
        let su = at_uv.get(1, 0).ok_or(OracleError::MissingDerivative)?;
        let sv = at_uv.get(0, 1).ok_or(OracleError::MissingDerivative)?;
        let r = at_uv.point() - *from;
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (g1, g2) = (su.dot(r), sv.dot(r));
        let det = a * c - b * b;
        if det <= 0.0 {
            break;
        }
        let (du, dv) = (-(c * g1 - b * g2) / det, -(a * g2 - b * g1) / det);
        let mut scale = 1.0;
        let mut moved = false;
        while scale > 1e-6 {
            let (nu, nv) = (clamped(u + scale * du, us), clamped(v + scale * dv, vs));
            let nd = (surface.evaluate(nu, nv)? - *from).length();
            if nd < d {
                (u, v, d, moved) = (nu, nv, nd, true);
                break;
            }
            scale /= 2.0;
        }
        if !moved {
            break;
        }
    }
    if d >= 0.25 * reach || d <= 1e-13 * reach {
        return Ok(None);
    }
    let point = surface.evaluate(u, v)?;
    let magnitude = [point.x, point.y, point.z, from.x, from.y, from.z]
        .iter()
        .fold(reach, |most, c| most.max(c.abs()));
    Ok(Some(Foot {
        u,
        v,
        point,
        distance: d,
        noise: 64.0 * f64::EPSILON * magnitude / d,
    }))
}

/// The integral about the loops, as they run.
fn round_loops(
    body: &Body,
    face: Handle<Face>,
    f: &dyn Fn(Point3, Vector3) -> f64,
    size: Option<f64>,
    rule: Rule,
) -> Result<f64> {
    let surface = body.faces().get(face)?.surface();
    let (us, vs) = (surface.u_domain(), surface.v_domain());
    let turn = turns(surface)?;
    let breaks = bends(us, surface.u_breaks(), turn[0]);
    let sides = stretches(body, face, turn)?;
    let foot = match rule.from {
        Some(from) => nearest(surface, &from)?,
        None => None,
    };
    // The integrand is only as exact as the point's distance is, in rounding.
    let noise = foot.as_ref().map_or(0.0, |foot| foot.noise);
    let accuracy = (
        rule.accuracy.0.max(noise),
        rule.accuracy.1.max(noise / 10.0),
    );
    let along = |stretch: Stretch<'_>, t: f64| -> Result<f64> {
        let (from, to) = stretch.range();
        let length = to - from;
        let (p, speed_u, speed_v) = stretch.at(t)?;
        // A step across may go round out of the domain, a side may not.
        let (pu, pv) = match stretch {
            Stretch::Side(..) => (within_domain(p.u, us)?, within_domain(p.v, vs)?),
            Stretch::Across { .. } => (p.u, p.v),
        };
        let weight = match &foot {
            Some(foot) => (pu - foot.u) * speed_v - (pv - foot.v) * speed_u,
            None => speed_v,
        };
        if weight == 0.0 {
            return Ok(0.0);
        }
        let value = |u: f64, v: f64| -> Result<f64> {
            // A point between the nearest point and the loop's point, which can
            // only be out of the domain by rounding.
            let (u, v) = (back(u, us, turn[0]), back(v, vs, turn[1]));
            if let Some(places) = rule.places
                && size.is_none()
            {
                let (point, normal) = places.at((u, v), || {
                    let at = surface.derivatives(u, v, 1)?;
                    let u_step = at.get(1, 0).ok_or(OracleError::MissingDerivative)?;
                    let v_step = at.get(0, 1).ok_or(OracleError::MissingDerivative)?;
                    Ok((at.point(), u_step.cross(v_step)))
                })?;
                return Ok(f(point, normal));
            }
            let at = surface.derivatives(u, v, 1)?;
            let u_step = at.get(1, 0).ok_or(OracleError::MissingDerivative)?;
            let v_step = at.get(0, 1).ok_or(OracleError::MissingDerivative)?;
            Ok(f(at.point(), u_step.cross(v_step)))
        };
        // Each piece is a range and what is integrated over it.
        type Piece<'a> = (f64, f64, Box<dyn FnMut(f64) -> Result<f64> + 'a>);
        let mut pieces: Vec<Piece<'_>> = Vec::new();
        match &foot {
            // Cut where the surface bends, where the integrand can jump: a
            // jump beside the end of a range is missed by both estimates.
            None => {
                let (low, high) = (us.start().min(pu), us.start().max(pu));
                let mut stops = breaks.clone();
                stops.retain(|&b| b > low && b < high);
                if pu < us.start() {
                    stops.reverse();
                }
                let mut from = us.start();
                for to in stops.into_iter().chain([pu]) {
                    pieces.push((from, to, Box::new(|u| value(u, pv))));
                    from = to;
                }
            }
            Some(foot) => {
                let end = surface.evaluate(back(pu, us, turn[0]), back(pv, vs, turn[1]))?;
                let chord = (end - foot.point).length();
                if chord == 0.0 {
                    return Ok(0.0);
                }
                // From the nearest point towards the loop's point, `s` runs
                // from 0 to 1. Near the nearest point the integrand is about
                // `d / (d² + (s chord)²)^(3/2)`, and `s = (d / chord) tan(angle)`
                // makes `f s ds` smooth in the angle. That only holds while the
                // surface is flat to within `d`, so it is used up to a few
                // times `d / chord`, and `s` itself from there.
                let scale = foot.distance / chord;
                let reach = (4.0 * scale).min(1.0);
                let (du, dv) = (pu - foot.u, pv - foot.v);
                let (u0, v0) = (foot.u, foot.v);
                pieces.push((
                    0.0,
                    (reach / scale).atan(),
                    Box::new(move |angle| {
                        let s = scale * angle.tan();
                        let ds = scale / (angle.cos() * angle.cos());
                        Ok(value(u0 + s * du, v0 + s * dv)? * s * ds)
                    }),
                ));
                if reach < 1.0 {
                    pieces.push((
                        reach,
                        1.0,
                        Box::new(move |s| Ok(value(u0 + s * du, v0 + s * dv)? * s)),
                    ));
                }
            }
        }
        // What the outer integral takes of error from these.
        let floor = (FLOOR * size.unwrap_or(0.0)).max(rule.least) / (weight.abs() * length);
        let ceiling = accuracy.0 / 100.0 * size.unwrap_or(0.0) / (weight.abs() * length);
        let mut flow = 0.0;
        for (from, to, mut inner) in pieces {
            flow += match size {
                None => fixed(from, to, &mut *inner)?,
                Some(_) => integrate(
                    from,
                    to,
                    Tol {
                        relative: accuracy.1,
                        ceiling,
                        floor,
                        noise: ROUNDING.max(noise),
                        shortcut: foot.is_none(),
                    },
                    &mut *inner,
                )?,
            };
        }
        Ok(weight * flow)
    };
    let mut own = 0.0;
    if size.is_none() {
        // The steps across are next to nothing and do not set the scale.
        for &side in sides.iter().filter(|s| matches!(s, Stretch::Side(..))) {
            let (from, to) = side.range();
            own += coarse_size(from, to, &mut |t| along(side, t))?;
        }
    }
    let Some(size) = size else {
        return Ok(own);
    };
    let mut total = 0.0;
    for &side in &sides {
        let (from, to) = side.range();
        let mut each = |t: f64| along(side, t);
        total += side.way()
            * integrate(
                from,
                to,
                Tol {
                    relative: accuracy.0,
                    ceiling: f64::INFINITY,
                    floor: (FLOOR * size).max(rule.least),
                    noise: ROUNDING.max(4.0 * accuracy.1),
                    shortcut: foot.is_none(),
                },
                &mut each,
            )?;
    }
    Ok(total)
}

/// How large the integrals about a set of faces are, coarsely: the scale below
/// which a side's own integral is the rounding of the others.
fn size_of(
    body: &Body,
    faces: &[(Handle<Face>, f64)],
    f: &dyn Fn(Point3, Vector3) -> f64,
    rule: Rule,
) -> Result<f64> {
    let mut size = 0.0;
    for &(face, _) in faces {
        size += round_loops(body, face, f, None, rule)?;
    }
    Ok(size)
}

/// The least error to ask of the integrals of `f` over `faces`: the rounding of
/// what `f` is the difference of. That is the integral of `|f|` with the normal
/// turned onto each axis in turn, for a flux at least that of the field's
/// length, which does not vanish where the field lies in the surface or the
/// faces' own fluxes cancel. Not for a field that has no bound on the body: a
/// sample next to its singularity would make this as large as it likes.
fn rounding_of(
    body: &Body,
    faces: &[(Handle<Face>, f64)],
    f: &dyn Fn(Point3, Vector3) -> f64,
    rule: Rule,
) -> Result<f64> {
    let turned = |p: Point3, normal: Vector3| {
        let a = normal.length();
        [
            Vector3::new(a, 0.0, 0.0),
            Vector3::new(0.0, a, 0.0),
            Vector3::new(0.0, 0.0, a),
        ]
        .into_iter()
        .map(|axis| f(p, axis).abs())
        .filter(|size| size.is_finite())
        .sum()
    };
    let relative = coordinate_noise(body)?.max(LINEAR);
    Ok(relative * size_of(body, faces, &turned, rule)?)
}

/// The rounding of a position relative to the body's size: a few roundings of
/// the largest coordinate over the distance across the vertices and the middles
/// of the edges.
fn coordinate_noise(body: &Body) -> Result<f64> {
    let mut points: Vec<Point3> = body.vertices().iter().map(|(_, v)| v.position()).collect();
    for (_, edge) in body.edges().iter() {
        let curve = edge.curve();
        let domain = curve.domain();
        points.push(curve.evaluate(domain.start() + domain.length() / 2.0)?);
    }
    let Some(&first) = points.first() else {
        return Ok(0.0);
    };
    let (far, across) = points.iter().fold((0.0_f64, 0.0_f64), |(far, across), p| {
        let largest = p.x.abs().max(p.y.abs()).max(p.z.abs());
        (far.max(largest), across.max((*p - first).length()))
    });
    Ok(if across > 0.0 {
        4.0 * f64::EPSILON * far / across
    } else {
        0.0
    })
}

/// The least error to ask of the integrals of a solid angle. Its field has no
/// bound at its point, so turned off a face it lies in it has no integral to
/// sample. The angle's own size, the whole sphere, serves as the scale.
fn angle_floor(body: &Body) -> Result<f64> {
    Ok(coordinate_noise(body)?.max(LINEAR) * 2.0 * TAU)
}

/// The integrals about the loops of each face, each times its weight, added.
fn weighted(
    body: &Body,
    faces: &[(Handle<Face>, f64)],
    f: &dyn Fn(Point3, Vector3) -> f64,
    rule: Rule,
) -> Result<f64> {
    let places = Places::default();
    let coarse = Rule {
        places: Some(&places),
        ..rule
    };
    let (least, size) = match rule.from {
        Some(_) => (angle_floor(body)?, size_of(body, faces, f, rule)?),
        None => {
            let least = rounding_of(body, faces, f, coarse)?;
            places.again();
            (least, size_of(body, faces, f, coarse)?)
        }
    };
    let rule = Rule { least, ..rule };
    let mut total = 0.0;
    for &(face, weight) in faces {
        total += weight * round_loops(body, face, f, Some(size), rule)?;
    }
    Ok(total)
}

fn all_faces(body: &Body, weight: impl Fn(&Face) -> f64) -> Vec<(Handle<Face>, f64)> {
    body.faces()
        .iter()
        .map(|(handle, face)| (handle, weight(face)))
        .collect()
}

/// The flux of a field out of the solid: the sum over its faces of the
/// integral of `field(p) · n`, with `n` pointing out.
fn flux(body: &Body, field: &dyn Fn(Point3) -> Vector3, rule: Rule) -> Result<f64> {
    let faces = all_faces(body, |_| 1.0);
    weighted(body, &faces, &|p, normal| field(p).dot(normal), rule)
}

/// The area of the body in mm²: the integral of `|S_u × S_v|` over each face.
pub fn area(body: &Body) -> Result<f64> {
    let faces = all_faces(body, |face| if face.same_sense() { 1.0 } else { -1.0 });
    within(BUDGET, || {
        weighted(body, &faces, &|_, normal| normal.length(), EXACT_RULE)
    })
}

/// The volume of the body in mm³, by the divergence theorem with the field
/// `p - r`, divided by 3. Negative for a body that is inside out.
pub fn volume(body: &Body) -> Result<f64> {
    let (_, vertex) = body.vertices().iter().next().ok_or(OracleError::Empty)?;
    let reference = vertex.position();
    let flux = within(BUDGET, || flux(body, &|p| p - reference, EXACT_RULE))?;
    Ok(flux / 3.0)
}

/// The solid angle in steradians that the body covers seen from `from`, with
/// [`BUDGET`] to do it in.
///
/// 4π inside and 0 outside: to within `1e-9` for the points of the tests that
/// are a tenth of a mm or more from the surface, and to within `1e-5` down to
/// `1e-7` mm from it, near a face, an edge or a corner. Nearer than that is not
/// checked, and under about `1e-9` of the body's size the coordinates' rounding
/// decides. The integrand's peak at the surface's nearest point is taken out by
/// integrating in polar coordinates about it (see the module's notes). Fails
/// with [`OracleError::Ambiguous`] where a second place of a surface is also
/// near the point, and with [`OracleError::TimedOut`] after the budget.
///
/// On a flat face of the boundary the face itself adds nothing, so the angle is
/// the part of the sphere the rest covers: 2π on a face, π on an edge of a box,
/// π/2 at its corner. On a curved face the integrand is singular at the point
/// and the result is only about right.
pub fn solid_angle(body: &Body, from: &Point3) -> Result<f64> {
    solid_angle_within(body, from, BUDGET)
}

/// [`solid_angle`] with the given time to do it in, after which it fails with
/// [`OracleError::TimedOut`].
pub fn solid_angle_within(body: &Body, from: &Point3, budget: Duration) -> Result<f64> {
    let flat = in_the_tangent_plane(body, from);
    let field = |p: Point3, normal: Vector3| seen(p - *from, normal, flat);
    let rule = Rule {
        accuracy: SOLID_ANGLE,
        from: Some(*from),
        least: 0.0,
        places: None,
    };
    let faces = all_faces(body, |_| 1.0);
    within(budget, || weighted(body, &faces, &field, rule))
}

/// The solid angle per unit of (u, v) of a surface at `offset` from the point,
/// with the area element `normal`. Nothing where the point is no more than
/// `flat` off the tangent plane: a height that is only rounding, divided by a
/// small `r³`, is as large as it likes next to a point that is on the surface.
fn seen(offset: Vector3, normal: Vector3, flat: f64) -> f64 {
    let r = offset.length();
    let height = offset.dot(normal);
    if r == 0.0 || height.abs() <= flat * normal.length() {
        0.0
    } else {
        height / (r * r * r)
    }
}

/// The height over a surface's tangent plane up to which `from` is in that
/// plane, to within the rounding of the coordinates.
fn in_the_tangent_plane(body: &Body, from: &Point3) -> f64 {
    let largest = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let magnitude = body.vertices().iter().fold(largest(*from), |most, (_, v)| {
        most.max(largest(v.position()))
    });
    64.0 * f64::EPSILON * magnitude
}

/// Whether the solid angle seen from `from` is over 2π. Not reliable for a
/// point on the boundary: there it is 2π on a flat face, and rounding decides.
pub fn contains(body: &Body, from: &Point3) -> Result<bool> {
    Ok(solid_angle(body, from)? > TAU)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{cylinder, half_cylinder, world};
    use geometry::Frame;
    use numeric::Tolerance;
    use std::f64::consts::{FRAC_PI_2, PI};

    fn tol() -> Tol {
        Tol {
            relative: EXACT.0,
            ceiling: f64::INFINITY,
            floor: 0.0,
            noise: ROUNDING,
            shortcut: true,
        }
    }

    /// `1 + ((x - 1)(x - 2)(x - 3))²`, with `x` from 0 to 4 over the range, is
    /// 1 at the middle and at the middles of the halves, and integrates to
    /// `4 + 1712/105` in `x`.
    #[test]
    fn an_integrand_that_is_flat_at_the_midpoint_samples_is_not_linear() {
        let ranges = [
            (0.0, 4.0),
            (0.0, FRAC_PI_2),
            (0.0, PI),
            (0.0, TAU),
            (-PI, PI),
            (1.0, 1.01),
        ];
        for (from, to) in ranges {
            let width: f64 = to - from;
            let mut f = |t: f64| {
                let x = 4.0 * ((t - from) / width);
                let g = (x - 1.0) * (x - 2.0) * (x - 3.0);
                Ok(1.0 + g * g)
            };
            let found = integrate(from, to, tol(), &mut f).unwrap();
            let wanted = width / 4.0 * (4.0 + 1712.0 / 105.0);
            assert!(
                (found - wanted).abs() <= 1e-10 * wanted,
                "{from} to {to}: {found}, not {wanted}"
            );
        }
    }

    #[test]
    fn a_linear_integrand_keeps_the_exact_midpoint_rule() {
        let found = integrate(0.0, 4.0, tol(), &mut |t| Ok(2.0 * t + 1.0)).unwrap();
        assert_eq!(found, 20.0);
        let through_zero = integrate(-3.0, 3.0, tol(), &mut |t| Ok(t)).unwrap();
        assert_eq!(through_zero, 0.0);
    }

    #[test]
    fn the_midpoint_rule_stands_up_to_and_at_the_rounding_of_the_gauss_sum() {
        for (ulps, stands) in [(63.0, true), (64.0, true), (65.0, false)] {
            let off = ulps * f64::EPSILON;
            assert_eq!(linear(1.0 + off, 1.0, 1.0, 0.0), stands, "{ulps}");
            assert_eq!(linear(1.0, 1.0 + off, 1.0, 0.0), stands, "{ulps}");
        }
    }

    #[test]
    fn the_midpoint_rule_stands_up_to_and_at_the_floor() {
        let floor = 1024.0 * f64::EPSILON;
        for (ulps, stands) in [(1023.0, true), (1024.0, true), (1025.0, false)] {
            let off = ulps * f64::EPSILON;
            assert_eq!(linear(1.0 + off, 1.0, 1.0, floor), stands, "{ulps}");
        }
    }

    /// 0.3 everywhere but a quarter of the way along, where it is one ulp
    /// more: the halves do not add up to the whole, so the midpoint value is
    /// not the result, though the Gauss sum agrees with it.
    #[test]
    fn halves_that_differ_from_the_whole_leave_the_midpoint_value_unused() {
        let (from, to) = (0.0, 3.0);
        let mut f = |t: f64| Ok(if t == 0.75 { 0.3_f64.next_up() } else { 0.3 });
        let midpoint = (to - from) * 0.3;
        let adaptive = Tol {
            shortcut: false,
            ..tol()
        };
        let adaptive = integrate(from, to, adaptive, &mut f).unwrap();
        assert_ne!(adaptive, midpoint);
        assert_eq!(integrate(from, to, tol(), &mut f).unwrap(), adaptive);
    }

    /// The largest coordinate is the point's in the first case and a vertex's
    /// in the second. The vertices of the cylinder reach 1002 mm along x.
    #[test]
    fn the_tangent_plane_band_is_64_roundings_of_the_largest_coordinate() {
        let body = cylinder_at_1000();
        for (from, largest) in [
            (Point3::new(1.0, -3000.0, 2.0), 3000.0),
            (Point3::new(1.0, 2.0, 3.0), 1002.0),
        ] {
            let found = in_the_tangent_plane(&body, &from);
            assert_eq!(found, 64.0 * f64::EPSILON * largest, "{from:?}");
        }
    }

    /// The whole sphere times the coordinates' rounding, which near the origin
    /// is not taken as less than [`LINEAR`].
    #[test]
    fn the_least_error_of_a_solid_angle_is_the_rounding_of_the_whole_sphere() {
        let near = cylinder(2.0, 3.0, &world(), Tolerance::default()).unwrap();
        let found = angle_floor(&near.body).unwrap();
        assert_eq!(found, LINEAR * 4.0 * PI);
        let found = angle_floor(&cylinder_at_1000()).unwrap();
        let wanted = 4.0 * f64::EPSILON * 1002.0 / 5.0 * 4.0 * PI;
        assert!(wanted > LINEAR * 4.0 * PI);
        assert!((found - wanted).abs() <= 1e-12 * wanted, "{found}");
    }

    fn cylinder_at_1000() -> Body {
        let at = Frame::new(
            Point3::new(1000.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            Tolerance::default(),
        )
        .unwrap();
        cylinder(2.0, 3.0, &at, Tolerance::default()).unwrap().body
    }

    /// The vertices of a cylinder are on its seam, so the distance across it
    /// comes from the middles of its circles.
    #[test]
    fn the_coordinates_rounding_is_taken_across_vertices_and_edge_middles() {
        let found = coordinate_noise(&cylinder_at_1000()).unwrap();
        // From (1002, 0, 0) the farthest is (998, 0, 3).
        let wanted = 4.0 * f64::EPSILON * 1002.0 / 5.0;
        assert!((found - wanted).abs() <= 1e-12 * wanted, "{found}");
    }

    /// A pass over the places of the one before gives, bit for bit, what a
    /// pass of its own gives. How often it asks the surface is not checked.
    #[test]
    fn a_second_coarse_pass_takes_the_places_of_the_first() {
        let drum = cylinder(2.0, 3.0, &world(), Tolerance::default()).unwrap();
        let half = half_cylinder(5.0, 2.0, &world(), Tolerance::default()).unwrap();
        let p = |_: Point3, n: Vector3| n.length();
        let q = |at: Point3, n: Vector3| (at - Point3::new(1.0, 2.0, 3.0)).dot(n);
        for body in [drum.body, cylinder_at_1000(), half.body] {
            let faces = all_faces(&body, |_| 1.0);
            let places = Places::default();
            let kept = Rule {
                places: Some(&places),
                ..EXACT_RULE
            };
            size_of(&body, &faces, &p, kept).unwrap();
            let seen = places.seen.borrow().len();
            assert!(seen > 0);
            places.again();
            let replayed = size_of(&body, &faces, &q, kept).unwrap();
            let own = size_of(&body, &faces, &q, EXACT_RULE).unwrap();
            assert_eq!(replayed.to_bits(), own.to_bits());
            assert_eq!(places.seen.borrow().len(), seen);
            assert_eq!(places.next.get(), Some(seen));
        }
    }

    /// The clock is read before the first rule and then once in every
    /// [`RULES_PER_LOOK`].
    #[test]
    fn a_time_that_runs_out_is_seen_within_the_rules_between_two_looks() {
        let none = within(Duration::ZERO, check_time);
        assert_eq!(none, Err(OracleError::TimedOut));
        within(Duration::from_secs(3600), || {
            for _ in 0..3 * RULES_PER_LOOK {
                check_time()?;
            }
            Ok(())
        })
        .unwrap();
        let late = within(Duration::from_secs(3600), || {
            check_time()?;
            // The time runs out here, just after a look.
            DEADLINE.set(Some(Instant::now()));
            for rule in 1..RULES_PER_LOOK {
                assert_eq!(check_time(), Ok(()), "{rule}");
            }
            check_time()
        });
        assert_eq!(late, Err(OracleError::TimedOut));
    }

    /// The area turned onto three axes is three times the area.
    #[test]
    fn the_least_error_is_the_rounding_of_the_turned_integrand() {
        let built = cylinder(2.0, 3.0, &world(), Tolerance::default()).unwrap();
        let faces = all_faces(
            &built.body,
            |face| {
                if face.same_sense() { 1.0 } else { -1.0 }
            },
        );
        let area = |_: Point3, normal: Vector3| normal.length();
        let found = rounding_of(&built.body, &faces, &area, EXACT_RULE).unwrap();
        let wanted = 3.0 * LINEAR * size_of(&built.body, &faces, &area, EXACT_RULE).unwrap();
        assert!((found - wanted).abs() <= 1e-9 * wanted, "{found}");
    }

    #[test]
    fn a_point_no_more_than_the_rounding_off_a_tangent_plane_is_in_it() {
        let flat: f64 = 0.25;
        let normal = Vector3::new(0.0, 0.0, 2.0);
        for (height, inside) in [
            (flat.next_down(), true),
            (flat, true),
            (flat.next_up(), false),
        ] {
            for height in [height, -height] {
                let found = seen(Vector3::new(0.0, 0.0, height), normal, flat);
                assert_eq!(found == 0.0, inside, "{height}");
            }
        }
    }
}
