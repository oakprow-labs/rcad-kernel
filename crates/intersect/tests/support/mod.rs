//! A checker for the results of intersecting two surfaces.
//!
//! It takes two surfaces, planes or cylinders, and a [`SurfaceIntersection`]
//! claimed for them, samples the result densely, and compares it with what
//! the surfaces say, using only closed forms and `geometry`'s nearest points.
//! It needs nothing from NURBS. Every rule is a [`Violation`], and
//! [`intersection_violations`] returns all of those it finds, so that a test
//! on a damaged result can assert that the rule it broke is among them.
//! [`check_intersection`] panics with the list.
//!
//! The rules, with the thresholds. `tol` is the tolerance's linear value,
//! and a distance equal to it is within it (`<=`).
//!
//! For each curve, at `samples` parameters evenly spaced over its domain:
//! - the point is within `tol` of each surface, else `CurveOffSurface`;
//! - each p-curve has the curve's domain exactly, else `PcurveDomainDiffers`;
//! - each p-curve's parameters are inside the surface's domains, taking a
//!   periodic `u` (a cylinder's, whatever its domain) modulo its period,
//!   else `PcurveOutsideDomain`; one that cannot be evaluated is
//!   `PcurveUnevaluable`;
//! - the surface at the p-curve is within `tol` of the curve, else
//!   `PcurveOffCurve`;
//! - the stated error is at least the largest of the four distances above,
//!   less `roundoff`, else `ErrorUnderstated`;
//! - the flag `closed` is true exactly when the curve's ends are within
//!   `tol`, else `ClosedFlagWrong`.
//!
//! Between curves: one lying within `tol + duplicate_reach` of another all
//! along is reported twice, `DuplicateBranch`.
//!
//! For each point: on both surfaces within `tol` (`PointOffSurface`); its
//! parameters give the point within `tol` on each (`PointParametersOff`); an
//! isolated point lists no curve and a crossing lists at least two
//! (`PointKindWrong`); each listed curve exists and has the point at the
//! listed parameter, within `tol` (`CrossingNotOnCurve`); no two entries name
//! one curve at one parameter (`CrossingEntryRepeated`).
//!
//! Against the surfaces, on a `grid` by `grid` grid over the first surface's
//! domains, with the second surface's closed-form signed distance `f`:
//! - if `|f| <= tol` at every node the surfaces are one carrier, and the
//!   result must be `Coincident` (`MissedCoincidence`); a `Coincident` result
//!   for anything else is `FalseCoincident`, its deviation is at least the
//!   largest `|f|` less `roundoff` (`DeviationUnderstated`), and its facing is
//!   that of the normals (`FacingWrong`);
//! - each grid edge whose ends have opposite signs holds a zero of `f`,
//!   found by bisection; if it is within `tol` of the second surface's
//!   patch, a curve or point must lie within `tol + reach` of it
//!   (`BranchMissing`);
//! - a node with `f` exactly zero and nodes of both signs around it is a
//!   crossing too, and is treated as a zero on an edge (`BranchMissing`);
//! - each other node inside the patch with `|f| <= tol` that is no larger
//!   than its neighbours must have one within `tol + reach` and a cell's
//!   diagonal (`UnreportedContact`), which is how a touch, with no sign
//!   change, is seen.
//!
//! Its limits: a touch that falls between grid nodes is not seen, and a loop
//! of the result smaller than a cell can be missed. A tangent band wider
//! than a cell, from a tolerance that is large against the surfaces, makes
//! the contact rule weak, not wrong. The scan is deterministic and uses no
//! random sampling.

use geometry::{
    Cylinder, GeometryError, ParameterRange, Plane, Point2, Point3, Surface, SurfaceNearest,
};
use numeric::Tolerance;
use rcad_intersect::{
    CurveParameter, Facing, IntersectionCurve, IntersectionPoint, PointKind, SurfaceIntersection,
};
use std::f64::consts::TAU;

/// Which of the two surfaces a violation is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Which {
    First,
    Second,
}

/// One rule a result breaks. Indices are positions in the result's lists.
#[derive(Debug, Clone, PartialEq)]
pub enum Violation {
    /// The surface is neither a plane nor a cylinder.
    Unsupported {
        which: Which,
    },
    /// The curve could not be evaluated over its own domain.
    CurveUnevaluable {
        curve: usize,
    },
    CurveOffSurface {
        curve: usize,
        which: Which,
        parameter: f64,
        distance: f64,
    },
    ErrorUnderstated {
        curve: usize,
        error: f64,
        measured: f64,
    },
    /// A p-curve could not be evaluated at a sample of its own domain.
    PcurveUnevaluable {
        curve: usize,
        which: Which,
    },
    PcurveOffCurve {
        curve: usize,
        which: Which,
        parameter: f64,
        distance: f64,
    },
    PcurveOutsideDomain {
        curve: usize,
        which: Which,
        parameter: f64,
    },
    PcurveDomainDiffers {
        curve: usize,
        which: Which,
    },
    ClosedFlagWrong {
        curve: usize,
        claimed: bool,
    },
    PointOffSurface {
        point: usize,
        which: Which,
        distance: f64,
    },
    PointParametersOff {
        point: usize,
        which: Which,
        distance: f64,
    },
    PointKindWrong {
        point: usize,
    },
    CrossingNotOnCurve {
        point: usize,
        entry: usize,
        distance: f64,
    },
    /// Two entries of one crossing name the same curve at the same
    /// parameter, so they are one branch and not two.
    CrossingEntryRepeated {
        point: usize,
        entry: usize,
        of: usize,
    },
    BranchMissing {
        at: Point3,
    },
    UnreportedContact {
        at: Point3,
    },
    DuplicateBranch {
        curve: usize,
        of: usize,
    },
    FalseCoincident {
        measured: f64,
    },
    DeviationUnderstated {
        deviation: f64,
        measured: f64,
    },
    MissedCoincidence,
    FacingWrong,
    FoundWithNoParts,
}

/// How densely the checker looks, and its two allowances.
#[derive(Debug, Clone)]
pub struct CheckOptions {
    /// Intervals of the sign grid along each parameter of the first surface.
    pub grid: usize,
    /// Samples of each curve.
    pub samples: usize,
    /// How far, in millimetres and beyond the tolerance, a reported curve or
    /// point may be from a zero the grid found: the sag of a sampled curve.
    pub reach: f64,
    /// How close, in millimetres and beyond the tolerance, two curves must be
    /// all along to count as one curve reported twice: the sag between two
    /// samplings of one curve, much less than `reach` so that two lines a
    /// tolerance's worth from touching are not taken for one.
    pub duplicate_reach: f64,
    /// What a stated error or deviation may fall short of what was measured
    /// by, in millimetres: the rounding of evaluating closed forms.
    pub roundoff: f64,
}

impl Default for CheckOptions {
    fn default() -> Self {
        Self {
            grid: 48,
            samples: 400,
            reach: 1e-2,
            duplicate_reach: 1e-4,
            roundoff: 1e-9,
        }
    }
}

impl CheckOptions {
    #[must_use]
    pub fn with_grid(mut self, grid: usize) -> Self {
        self.grid = grid;
        self
    }

    #[must_use]
    pub fn with_samples(mut self, samples: usize) -> Self {
        self.samples = samples;
        self
    }

    #[must_use]
    pub fn with_reach(mut self, reach: f64) -> Self {
        self.reach = reach;
        self
    }

    #[must_use]
    pub fn with_duplicate_reach(mut self, duplicate_reach: f64) -> Self {
        self.duplicate_reach = duplicate_reach;
        self
    }

    #[must_use]
    pub fn with_roundoff(mut self, roundoff: f64) -> Self {
        self.roundoff = roundoff;
        self
    }
}

/// Every rule that `result` breaks for these two surfaces.
pub fn intersection_violations(
    first: &dyn Surface,
    second: &dyn Surface,
    result: &SurfaceIntersection,
    tolerance: Tolerance,
    options: &CheckOptions,
) -> Vec<Violation> {
    let mut out = Vec::new();
    let (Some(a), Some(b)) = (Shape::of(first), Shape::of(second)) else {
        for (which, surface) in [(Which::First, first), (Which::Second, second)] {
            if Shape::of(surface).is_none() {
                out.push(Violation::Unsupported { which });
            }
        }
        return out;
    };
    let checker = Checker {
        surfaces: [(first, a), (second, b)],
        tol: tolerance,
        options,
    };
    checker.run(result, &mut out);
    out
}

/// Panics, listing every violation, if `result` is wrong for the surfaces.
pub fn check_intersection(
    first: &dyn Surface,
    second: &dyn Surface,
    result: &SurfaceIntersection,
    tolerance: Tolerance,
    options: &CheckOptions,
) {
    let violations = intersection_violations(first, second, result, tolerance, options);
    assert!(
        violations.is_empty(),
        "intersection result rejected: {violations:#?}"
    );
}

/// A surface the checker knows in closed form.
#[derive(Clone, Copy)]
enum Shape<'a> {
    Plane(&'a Plane),
    Cylinder(&'a Cylinder),
}

impl<'a> Shape<'a> {
    fn of(surface: &'a dyn Surface) -> Option<Self> {
        let any = surface.as_any();
        any.downcast_ref::<Plane>()
            .map(Self::Plane)
            .or_else(|| any.downcast_ref::<Cylinder>().map(Self::Cylinder))
    }

    /// The signed distance of `p` from the whole carrier: height above a
    /// plane, radial distance less the radius for a cylinder.
    fn implicit(&self, p: Point3) -> f64 {
        match self {
            Self::Plane(plane) => {
                let f = plane.frame();
                (p - f.origin()).dot(f.z_axis())
            }
            Self::Cylinder(cylinder) => {
                let f = cylinder.frame();
                let d = p - f.origin();
                d.dot(f.x_axis()).hypot(d.dot(f.y_axis())) - cylinder.radius()
            }
        }
    }

    fn nearest(&self, p: Point3, tol: Tolerance) -> Result<SurfaceNearest, GeometryError> {
        match self {
            Self::Plane(plane) => plane.nearest_point(p),
            Self::Cylinder(cylinder) => cylinder.nearest_point(p, tol),
        }
    }
}

/// Whether `value <= limit`; false for NaN, which no limit contains.
fn within(value: f64, limit: f64) -> bool {
    value <= limit
}

fn gap(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// `x` brought into `domain`: as it is, or if `periodic` then moved by whole
/// turns to where it lies in the domain, or if it is outside by no more than
/// rounding then clamped.
fn into_domain(domain: ParameterRange, x: f64, periodic: bool) -> Option<f64> {
    const SLACK: f64 = 1e-9;
    if x >= domain.start() && x <= domain.end() {
        return Some(x);
    }
    if periodic {
        let moved = domain.start() + (x - domain.start()).rem_euclid(TAU);
        if moved <= domain.end() + SLACK {
            return Some(moved.min(domain.end()));
        }
    }
    if x >= domain.start() - SLACK && x <= domain.end() + SLACK {
        return Some(x.clamp(domain.start(), domain.end()));
    }
    None
}

/// The point of `surface` at `uv`, `None` if `uv` is outside its domains. A
/// cylinder's `u` is an angle and is taken modulo a turn.
fn point_at(surface: &dyn Surface, shape: Shape<'_>, uv: Point2) -> Option<Point3> {
    let periodic = matches!(shape, Shape::Cylinder(_));
    let u = into_domain(surface.u_domain(), uv.u, periodic)?;
    let v = into_domain(surface.v_domain(), uv.v, false)?;
    surface.evaluate(u, v).ok()
}

fn squared_distance_to_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let length_squared = ab.dot(ab);
    let t = if length_squared > 0.0 {
        ((p - a).dot(ab) / length_squared).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let d = p - (a + ab * t);
    d.dot(d)
}

/// A curve as a polyline.
type Polyline = Vec<Point3>;

fn distance_to_polyline(p: Point3, line: &Polyline) -> f64 {
    match line.as_slice() {
        [] => f64::INFINITY,
        [only] => gap(p, *only),
        _ => line
            .windows(2)
            .map(|w| squared_distance_to_segment(p, w[0], w[1]))
            .fold(f64::INFINITY, f64::min)
            .sqrt(),
    }
}

/// The distance from `p` to curve `on.curve` at `on.parameter`, infinite if
/// there is no such curve or parameter.
fn curve_gap(p: Point3, on: &CurveParameter, curves: &[IntersectionCurve]) -> f64 {
    curves
        .get(on.curve)
        .and_then(|c| c.curve.evaluate(on.parameter).ok())
        .map_or(f64::INFINITY, |q| gap(p, q))
}

/// The most violations of each grid rule listed: one missing line crosses
/// many cells.
const GRID_LIMIT: usize = 8;

const BOTH: [Which; 2] = [Which::First, Which::Second];

struct Checker<'a> {
    surfaces: [(&'a dyn Surface, Shape<'a>); 2],
    tol: Tolerance,
    options: &'a CheckOptions,
}

impl Checker<'_> {
    fn limit(&self) -> f64 {
        self.tol.linear()
    }

    /// How far a reported curve or point may be from a zero it should cover.
    fn reach(&self) -> f64 {
        self.limit() + self.options.reach
    }

    fn surface(&self, which: Which) -> &dyn Surface {
        self.surfaces[which as usize].0
    }

    fn shape(&self, which: Which) -> Shape<'_> {
        self.surfaces[which as usize].1
    }

    /// The distance from `p` to the patch of one surface, infinite if it
    /// cannot be told.
    fn distance(&self, which: Which, p: Point3) -> f64 {
        self.shape(which)
            .nearest(p, self.tol)
            .map_or(f64::INFINITY, |n| n.distance)
    }

    fn in_patch(&self, p: Point3) -> bool {
        self.distance(Which::Second, p) <= self.limit()
    }

    /// Whether a distance breaks the limit; an unknown one does.
    fn too_far(&self, distance: f64) -> bool {
        !within(distance, self.limit())
    }

    fn run(&self, result: &SurfaceIntersection, out: &mut Vec<Violation>) {
        let curves = result.curves();
        let points = result.points();
        let lines: Vec<Polyline> = curves
            .iter()
            .enumerate()
            .map(|(i, c)| self.check_curve(i, c, out))
            .collect();
        self.check_duplicates(&lines, out);
        for (i, point) in points.iter().enumerate() {
            self.check_point(i, point, curves, out);
        }
        if let SurfaceIntersection::Coincident {
            facing, deviation, ..
        } = result
        {
            self.check_coincident(*facing, *deviation, out);
            return;
        }
        if matches!(result, SurfaceIntersection::Found { .. })
            && curves.is_empty()
            && points.is_empty()
        {
            out.push(Violation::FoundWithNoParts);
        }
        let spots: Vec<Point3> = points.iter().map(|p| p.point).collect();
        self.check_grid(&lines, &spots, out);
    }

    fn check_curve(&self, i: usize, c: &IntersectionCurve, out: &mut Vec<Violation>) -> Polyline {
        let domain = c.curve.domain();
        let n = self.options.samples.max(2);
        let pcurves = [&c.pcurve_first, &c.pcurve_second];
        let differs = pcurves.map(|p| p.domain() != domain);
        // The worst distance and where, of the curve from each surface and
        // of each p-curve's surface point from the curve.
        let mut off = [(0.0_f64, 0.0_f64); 2];
        let mut pcurve_off = [(0.0_f64, 0.0_f64); 2];
        let mut outside = [None; 2];
        let mut unevaluable = [false; 2];
        let mut line = Polyline::with_capacity(n);
        for (s, which) in BOTH.into_iter().enumerate() {
            if differs[s] {
                out.push(Violation::PcurveDomainDiffers { curve: i, which });
            }
        }
        for k in 0..n {
            let t = if k + 1 == n {
                domain.end()
            } else {
                domain.start() + domain.length() * k as f64 / (n - 1) as f64
            };
            let Ok(p) = c.curve.evaluate(t) else {
                out.push(Violation::CurveUnevaluable { curve: i });
                return Polyline::new();
            };
            line.push(p);
            for (s, which) in BOTH.into_iter().enumerate() {
                let d = self.distance(which, p);
                if d > off[s].0 || d.is_nan() {
                    off[s] = (d, t);
                }
                if differs[s] {
                    continue;
                }
                let Ok(uv) = pcurves[s].evaluate(t) else {
                    unevaluable[s] = true;
                    continue;
                };
                match point_at(self.surface(which), self.shape(which), uv) {
                    None => outside[s] = outside[s].or(Some(t)),
                    Some(q) => {
                        let d = gap(p, q);
                        if d > pcurve_off[s].0 || d.is_nan() {
                            pcurve_off[s] = (d, t);
                        }
                    }
                }
            }
        }
        for (s, which) in BOTH.into_iter().enumerate() {
            if self.too_far(off[s].0) {
                out.push(Violation::CurveOffSurface {
                    curve: i,
                    which,
                    parameter: off[s].1,
                    distance: off[s].0,
                });
            }
            if unevaluable[s] {
                out.push(Violation::PcurveUnevaluable { curve: i, which });
            }
            if let Some(parameter) = outside[s] {
                out.push(Violation::PcurveOutsideDomain {
                    curve: i,
                    which,
                    parameter,
                });
            }
            if self.too_far(pcurve_off[s].0) {
                out.push(Violation::PcurveOffCurve {
                    curve: i,
                    which,
                    parameter: pcurve_off[s].1,
                    distance: pcurve_off[s].0,
                });
            }
        }
        let measured = off
            .iter()
            .chain(&pcurve_off)
            .map(|w| w.0)
            .fold(0.0, f64::max);
        if !within(measured, c.error + self.options.roundoff) {
            out.push(Violation::ErrorUnderstated {
                curve: i,
                error: c.error,
                measured,
            });
        }
        let closed = gap(line[0], line[n - 1]) <= self.limit();
        if c.closed != closed {
            out.push(Violation::ClosedFlagWrong {
                curve: i,
                claimed: c.closed,
            });
        }
        line
    }

    fn check_duplicates(&self, lines: &[Polyline], out: &mut Vec<Violation>) {
        let within = |a: &Polyline, b: &Polyline| {
            !a.is_empty()
                && !b.is_empty()
                && a.iter().all(|p| {
                    distance_to_polyline(*p, b) <= self.limit() + self.options.duplicate_reach
                })
        };
        for j in 1..lines.len() {
            for i in 0..j {
                if within(&lines[j], &lines[i]) {
                    out.push(Violation::DuplicateBranch { curve: j, of: i });
                } else if within(&lines[i], &lines[j]) {
                    out.push(Violation::DuplicateBranch { curve: i, of: j });
                }
            }
        }
    }

    fn check_point(
        &self,
        i: usize,
        point: &IntersectionPoint,
        curves: &[IntersectionCurve],
        out: &mut Vec<Violation>,
    ) {
        for (which, uv) in [
            (Which::First, point.uv_first),
            (Which::Second, point.uv_second),
        ] {
            let distance = self.distance(which, point.point);
            if self.too_far(distance) {
                out.push(Violation::PointOffSurface {
                    point: i,
                    which,
                    distance,
                });
            }
            let distance = point_at(self.surface(which), self.shape(which), uv)
                .map_or(f64::INFINITY, |q| gap(point.point, q));
            if self.too_far(distance) {
                out.push(Violation::PointParametersOff {
                    point: i,
                    which,
                    distance,
                });
            }
        }
        let kind_right = match point.kind {
            PointKind::Isolated => point.on_curves.is_empty(),
            PointKind::Crossing => point.on_curves.len() >= 2,
            _ => false,
        };
        if !kind_right {
            out.push(Violation::PointKindWrong { point: i });
        }
        for (entry, on) in point.on_curves.iter().enumerate() {
            if let Some(of) = point.on_curves[..entry]
                .iter()
                .position(|e| e.curve == on.curve && (e.parameter - on.parameter).abs() <= 1e-9)
            {
                out.push(Violation::CrossingEntryRepeated {
                    point: i,
                    entry,
                    of,
                });
            }
            let distance = curve_gap(point.point, on, curves);
            if self.too_far(distance) {
                out.push(Violation::CrossingNotOnCurve {
                    point: i,
                    entry,
                    distance,
                });
            }
        }
    }

    /// The nodes of the grid over the first surface, each with the second
    /// carrier's signed distance.
    fn grid(&self) -> Option<Grid> {
        let first = self.surface(Which::First);
        let second = self.shape(Which::Second);
        let n = self.options.grid.max(2);
        let at = |d: ParameterRange, k: usize| {
            if k == n {
                d.end()
            } else {
                d.start() + d.length() * k as f64 / n as f64
            }
        };
        let mut nodes = Vec::with_capacity((n + 1) * (n + 1));
        for iu in 0..=n {
            for iv in 0..=n {
                let (u, v) = (at(first.u_domain(), iu), at(first.v_domain(), iv));
                let p = first.evaluate(u, v).ok()?;
                nodes.push(Node {
                    u,
                    v,
                    p,
                    f: second.implicit(p),
                });
            }
        }
        Some(Grid { n, nodes })
    }

    fn check_coincident(&self, facing: Facing, deviation: f64, out: &mut Vec<Violation>) {
        let Some(grid) = self.grid() else { return };
        let measured = grid.nodes.iter().map(|n| n.f.abs()).fold(0.0, f64::max);
        if self.too_far(measured) {
            out.push(Violation::FalseCoincident { measured });
            return;
        }
        if !within(measured, deviation + self.options.roundoff) {
            out.push(Violation::DeviationUnderstated {
                deviation,
                measured,
            });
        }
        let wrong = grid.nodes.iter().any(|node| {
            let dot = (|| {
                let n1 = self.surface(Which::First).normal(node.u, node.v).ok()?;
                let near = self.shape(Which::Second).nearest(node.p, self.tol).ok()?;
                let n2 = self.surface(Which::Second).normal(near.u, near.v).ok()?;
                Some(n1.dot(n2))
            })();
            dot.is_some_and(|dot| (dot > 0.0) != (facing == Facing::Same))
        });
        if wrong {
            out.push(Violation::FacingWrong);
        }
    }

    fn reported_near(&self, p: Point3, radius: f64, lines: &[Polyline], spots: &[Point3]) -> bool {
        lines.iter().any(|l| distance_to_polyline(p, l) <= radius)
            || spots.iter().any(|q| gap(p, *q) <= radius)
    }

    fn check_grid(&self, lines: &[Polyline], spots: &[Point3], out: &mut Vec<Violation>) {
        let Some(grid) = self.grid() else { return };
        if grid.nodes.iter().all(|n| n.f.abs() <= self.limit()) {
            out.push(Violation::MissedCoincidence);
            return;
        }
        let mut missing = 0;
        for (a, b) in grid.edges() {
            let (na, nb) = (&grid.nodes[a], &grid.nodes[b]);
            let opposite = na.f * nb.f < 0.0;
            if !opposite || missing >= GRID_LIMIT {
                continue;
            }
            let zero = self.bisect(na, nb);
            if self.in_patch(zero) && !self.reported_near(zero, self.reach(), lines, spots) {
                out.push(Violation::BranchMissing { at: zero });
                missing += 1;
            }
        }
        let mut unreported = 0;
        for (index, node) in grid.nodes.iter().enumerate() {
            if node.f.abs() > self.limit() || !self.in_patch(node.p) {
                continue;
            }
            let around = grid.around(index);
            if node.f == 0.0 && around.positive && around.negative {
                // A zero exactly on a node, with the sign changing across it:
                // a crossing as much as one found on an edge.
                if missing < GRID_LIMIT && !self.reported_near(node.p, self.reach(), lines, spots) {
                    out.push(Violation::BranchMissing { at: node.p });
                    missing += 1;
                }
                continue;
            }
            if node.f.abs() > around.smallest || unreported >= GRID_LIMIT {
                continue;
            }
            if !self.reported_near(node.p, self.reach() + around.cell, lines, spots) {
                out.push(Violation::UnreportedContact { at: node.p });
                unreported += 1;
            }
        }
    }

    /// The zero of the carrier's signed distance between two nodes of
    /// opposite sign, on the straight line of their parameters.
    fn bisect(&self, a: &Node, b: &Node) -> Point3 {
        let first = self.surface(Which::First);
        let second = self.shape(Which::Second);
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        let mut best = a.p;
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let (u, v) = (a.u + (b.u - a.u) * mid, a.v + (b.v - a.v) * mid);
            let Ok(p) = first.evaluate(u, v) else { break };
            best = p;
            let f = second.implicit(p);
            if f == 0.0 {
                break;
            }
            if (f > 0.0) == (a.f > 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        best
    }
}

struct Node {
    u: f64,
    v: f64,
    p: Point3,
    f: f64,
}

struct Grid {
    n: usize,
    nodes: Vec<Node>,
}

impl Grid {
    /// Each pair of nodes next to each other along a parameter.
    fn edges(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let stride = self.n + 1;
        (0..stride).flat_map(move |iu| {
            (0..stride).flat_map(move |iv| {
                let here = iu * stride + iv;
                let along_v = (iv < self.n).then_some((here, here + 1));
                let along_u = (iu < self.n).then_some((here, here + stride));
                along_v.into_iter().chain(along_u)
            })
        })
    }

    /// What the eight nodes around a node say.
    fn around(&self, index: usize) -> Around {
        let stride = (self.n + 1) as isize;
        let (iu, iv) = (index as isize / stride, index as isize % stride);
        let mut around = Around {
            smallest: f64::INFINITY,
            cell: 0.0,
            positive: false,
            negative: false,
        };
        for du in -1..=1_isize {
            for dv in -1..=1_isize {
                let (ju, jv) = (iu + du, iv + dv);
                if (du, dv) == (0, 0) || ju < 0 || jv < 0 || ju >= stride || jv >= stride {
                    continue;
                }
                let other = &self.nodes[(ju * stride + jv) as usize];
                around.smallest = around.smallest.min(other.f.abs());
                around.cell = around.cell.max(gap(self.nodes[index].p, other.p));
                around.positive |= other.f > 0.0;
                around.negative |= other.f < 0.0;
            }
        }
        around
    }
}

/// The eight nodes around one: the smallest `|f|` among them, the longest
/// step to one in space, and whether any is positive or negative.
struct Around {
    smallest: f64,
    cell: f64,
    positive: bool,
    negative: bool,
}
