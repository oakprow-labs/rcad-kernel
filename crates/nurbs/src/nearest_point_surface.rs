//! The point of a spline surface nearest to a point.
//!
//! Each knot-span cell is a smooth piece. The distance from `p` to `S(u, v)`
//! is sampled on a grid over every cell, and each sampled local minimum seeds a
//! safeguarded Newton descent held inside the cell's rectangle (a step that
//! lengthens the distance is halved, and a direction that is not a
//! descent direction is replaced by the steepest one). A minimum on the edge
//! of a cell that is not an edge of the domain counts only if the distance
//! does not fall on the other side of it, and a closed direction's seam counts
//! as such an edge.

use crate::NurbsSurface;
use geometry::{GeometryError, ParameterRange, Point3, Side, Surface, SurfaceNearest};
use numeric::Tolerance;

/// Samples of the distance per cell, per degree plus one, in each direction.
const STEPS_PER_DEGREE: usize = 3;

/// The most Newton steps one seed gets.
const MAX_STEPS: usize = 100;

/// The most times a step is halved before the seed is taken as converged.
const MAX_HALVINGS: usize = 40;

/// How far, relative to `|S_u| |S - p|`, the slope across a knot may be on the
/// wrong side of zero and still count as zero. A foot that lands exactly on a
/// knot line has the same slope on both sides, up to rounding.
const KNOT_SLACK: f64 = 1e-12;

/// How far apart, relative to the largest coordinate of the control points,
/// rounding may leave a point of the surface computed in two ways. Where `p` is
/// on the surface that is all there is of `S - p`, and it can point either way.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// A step shorter than this fraction of the cell cannot lower the distance
/// beyond rounding.
const CONVERGED: f64 = 1e-15;

#[derive(Clone, Copy)]
struct Foot {
    u: f64,
    v: f64,
    point: Point3,
    distance: f64,
    /// Whether it is a minimum across the knot lines it is on without allowing
    /// for the rounding of the coordinates.
    sure: bool,
}

/// A knot-span cell, `(start, end)` in each parameter.
#[derive(Clone, Copy)]
struct Cell {
    u: (f64, f64),
    v: (f64, f64),
}

/// The side of a cell's interior at `t` in a direction spanning `(start, end)`.
fn inside((_, end): (f64, f64), t: f64) -> Side {
    if t == end { Side::Before } else { Side::After }
}

/// The slopes and curvatures of the squared distance at one point, with the
/// speeds and the distance that the slopes are compared with.
struct Slope {
    gu: f64,
    gv: f64,
    huu: f64,
    huv: f64,
    hvv: f64,
    speed_u: f64,
    speed_v: f64,
    distance: f64,
}

fn finite(value: f64) -> Result<f64, GeometryError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(GeometryError::Overflow)
    }
}

/// The distinct values of a clamped knot list, ascending.
fn distinct(knots: &[f64]) -> Vec<f64> {
    let mut all = knots.to_vec();
    all.dedup();
    all
}

fn lerp((start, end): (f64, f64), i: usize, n: usize) -> f64 {
    if i == n {
        end
    } else {
        start + (end - start) * (i as f64 / n as f64)
    }
}

fn clamp(value: f64, (start, end): (f64, f64)) -> f64 {
    value.max(start).min(end)
}

impl NurbsSurface {
    /// The point of the surface nearest to `p`.
    ///
    /// The parameters are inside the domain. A foot on a knot line or an edge
    /// of the domain is returned exactly there, and where a closed direction's
    /// foot is on the seam, the start of the domain is returned.
    ///
    /// A direction is closed if the two edges of the domain in it are within
    /// the linear tolerance of each other at every sampled point (the knots
    /// and the middle of every span of the other parameter). Its seam is then
    /// treated as a knot line: the foot there counts only if the distance also
    /// rises after the start and does not rise into the end, and at a corner
    /// of two closed directions that holds in each separately.
    ///
    /// The candidates are the local minima of the distance on each cell,
    /// found by sampling it at `3 * (degree + 1)` steps in each parameter,
    /// descending from every sampled local minimum by Newton steps, and
    /// keeping those that are also minima across the cell's edges (exactly
    /// zero slope counts). The nearest wins, and equal distances go to the
    /// smaller parameters.
    ///
    /// A foot on a knot line or a seam may be a minimum only up to the rounding
    /// of the coordinates, as for a point on the surface. It counts, for the
    /// answer and for a tie, only if it is nearer by more than the linear
    /// tolerance than every foot that is a minimum without that allowance, or
    /// if there is no such foot.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if two feet more than the linear
    ///   tolerance apart are equally near: their distances differ by the
    ///   tolerance or less, exactly the tolerance included. On the axis of a
    ///   surface of revolution every foot is as near, but the answer is then
    ///   only sure to be ambiguous if two minima are found;
    /// - [`GeometryError::UndefinedNormal`] if the nearest point is where the
    ///   surface has no normal, such as a side collapsed to a point;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`,
    ///   or a rational spline's weights leave no sure digits in a derivative.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<SurfaceNearest, GeometryError> {
        if !p.is_finite() {
            return Err(GeometryError::NonFinitePoint);
        }
        let us = distinct(self.u_knots().as_slice());
        let vs = distinct(self.v_knots().as_slice());
        let closed = (
            self.is_closed(true, &us, &vs, tolerance)?,
            self.is_closed(false, &us, &vs, tolerance)?,
        );
        let rounding = ROUNDING * self.reach();
        let mut feet = Vec::new();
        for ucell in us.windows(2) {
            for vcell in vs.windows(2) {
                let cell = Cell {
                    u: (ucell[0], ucell[1]),
                    v: (vcell[0], vcell[1]),
                };
                for (u, v) in self.seeds(&cell, p)? {
                    let (u, v) = self.descend(&cell, p, u, v)?;
                    if let Some(foot) = self.accept(&cell, p, (u, v), closed, rounding)? {
                        feet.push(foot);
                    }
                }
            }
        }
        let linear = tolerance.linear();
        let feet = trusted(feet, linear);
        let best = feet
            .iter()
            .min_by(|a, b| {
                a.distance
                    .total_cmp(&b.distance)
                    .then(a.u.total_cmp(&b.u))
                    .then(a.v.total_cmp(&b.v))
            })
            .ok_or(GeometryError::Overflow)?;
        let tied = feet.iter().any(|f| {
            (f.point - best.point).length() > linear && f.distance - best.distance <= linear
        });
        if tied {
            return Err(GeometryError::AmbiguousNearest { point: p });
        }
        self.normal(best.u, best.v)?;
        Ok(SurfaceNearest::new(best.u, best.v, best.distance))
    }

    /// Whether the two edges of the domain in one parameter (`u` if `along_u`)
    /// are within the linear tolerance at every sampled value of the other.
    fn is_closed(
        &self,
        along_u: bool,
        us: &[f64],
        vs: &[f64],
        tolerance: Tolerance,
    ) -> Result<bool, GeometryError> {
        let (own, other) = if along_u { (us, vs) } else { (vs, us) };
        let (first, last) = (own[0], own[own.len() - 1]);
        let mut at = other.to_vec();
        at.extend(other.windows(2).map(|w| w[0] + (w[1] - w[0]) / 2.0));
        for t in at {
            let (a, b) = if along_u {
                (self.evaluate(first, t)?, self.evaluate(last, t)?)
            } else {
                (self.evaluate(t, first)?, self.evaluate(t, last)?)
            };
            if (a - b).length() > tolerance.linear() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The distance from `p` to the surface at `(u, v)`.
    fn gap(&self, u: f64, v: f64, p: Point3) -> Result<f64, GeometryError> {
        finite((self.evaluate(u, v)? - p).length())
    }

    /// The largest absolute coordinate of the control points.
    fn reach(&self) -> f64 {
        let points = self.control_points().iter();
        points.fold(0.0, |most, q| {
            most.max(q.x.abs()).max(q.y.abs()).max(q.z.abs())
        })
    }

    /// The sampled local minima of the distance on a cell: samples no
    /// neighbour of which is strictly nearer.
    fn seeds(&self, cell: &Cell, p: Point3) -> Result<Vec<(f64, f64)>, GeometryError> {
        let nu = STEPS_PER_DEGREE * (self.u_degree() + 1);
        let nv = STEPS_PER_DEGREE * (self.v_degree() + 1);
        let mut gaps = vec![vec![0.0; nv + 1]; nu + 1];
        for (i, row) in gaps.iter_mut().enumerate() {
            for (j, gap) in row.iter_mut().enumerate() {
                *gap = self.gap(lerp(cell.u, i, nu), lerp(cell.v, j, nv), p)?;
            }
        }
        let mut seeds = Vec::new();
        for i in 0..=nu {
            for j in 0..=nv {
                let nearer = (i.saturating_sub(1)..=(i + 1).min(nu)).any(|a| {
                    (j.saturating_sub(1)..=(j + 1).min(nv)).any(|b| gaps[a][b] < gaps[i][j])
                });
                if !nearer {
                    seeds.push((lerp(cell.u, i, nu), lerp(cell.v, j, nv)));
                }
            }
        }
        Ok(seeds)
    }

    /// The slopes and curvatures at `(u, v)`, with the one-sided partials on
    /// the given sides.
    fn slope(
        &self,
        (u, v): (f64, f64),
        (u_side, v_side): (Side, Side),
        p: Point3,
    ) -> Result<Slope, GeometryError> {
        let ders = self.derivatives_from(u, v, 2, u_side, v_side)?;
        let missing = GeometryError::UnsupportedDerivativeOrder {
            requested: 2,
            max: 1,
        };
        let get = |i, j| ders.get(i, j).ok_or(missing);
        let (su, sv) = (get(1, 0)?, get(0, 1)?);
        let (suu, suv, svv) = (get(2, 0)?, get(1, 1)?, get(0, 2)?);
        let r = ders.point() - p;
        Ok(Slope {
            gu: finite(su.dot(r))?,
            gv: finite(sv.dot(r))?,
            huu: finite(su.dot(su) + suu.dot(r))?,
            huv: finite(su.dot(sv) + suv.dot(r))?,
            hvv: finite(sv.dot(sv) + svv.dot(r))?,
            speed_u: finite(su.length())?,
            speed_v: finite(sv.length())?,
            distance: finite(r.length())?,
        })
    }

    /// Newton descent from `(u, v)` held inside the cell. Each step is halved
    /// until it does not lengthen the distance (a step too small to change the
    /// rounded distance still counts, as the distance is flat at a minimum), and the descent ends where every free
    /// slope is zero and every other pushes out of the cell, or no step helps.
    fn descend(
        &self,
        cell: &Cell,
        p: Point3,
        mut u: f64,
        mut v: f64,
    ) -> Result<(f64, f64), GeometryError> {
        let mut here = self.gap(u, v, p)?;
        let (wu, wv) = (cell.u.1 - cell.u.0, cell.v.1 - cell.v.0);
        for _ in 0..MAX_STEPS {
            let sides = (inside(cell.u, u), inside(cell.v, v));
            let s = self.slope((u, v), sides, p)?;
            let fixed_u =
                s.gu == 0.0 || (u == cell.u.0 && s.gu > 0.0) || (u == cell.u.1 && s.gu < 0.0);
            let fixed_v =
                s.gv == 0.0 || (v == cell.v.0 && s.gv > 0.0) || (v == cell.v.1 && s.gv < 0.0);
            let (du, dv) = match (fixed_u, fixed_v) {
                (true, true) => break,
                (false, true) => (direction_1d(s.gu, s.huu, wu), 0.0),
                (true, false) => (0.0, direction_1d(s.gv, s.hvv, wv)),
                (false, false) => direction_2d(&s, (wu, wv)),
            };
            if du.abs() <= CONVERGED * wu && dv.abs() <= CONVERGED * wv {
                break;
            }
            let mut t = 1.0;
            let mut moved = false;
            for _ in 0..MAX_HALVINGS {
                let next = (clamp(u + t * du, cell.u), clamp(v + t * dv, cell.v));
                let there = self.gap(next.0, next.1, p)?;
                if there <= here {
                    (u, v, here, moved) = (next.0, next.1, there, true);
                    break;
                }
                t /= 2.0;
            }
            if !moved {
                break;
            }
        }
        Ok((u, v))
    }

    /// The foot at `(u, v)` if it is a minimum across the edges of the cell
    /// that it lies on, with a closed direction's end moved to its start.
    /// `rounding` is the length by which `S - p` may be off; a foot that is a
    /// minimum only with that allowance is not sure.
    fn accept(
        &self,
        cell: &Cell,
        p: Point3,
        (u, v): (f64, f64),
        closed: (bool, bool),
        rounding: f64,
    ) -> Result<Option<Foot>, GeometryError> {
        let (ud, vd) = (self.u_domain(), self.v_domain());
        let own = (inside(cell.u, u), inside(cell.v, v));
        let across_u = Across::new(cell.u, ud, closed.0);
        let across_v = Across::new(cell.v, vd, closed.1);
        let mut sure = true;
        if let Some((at, side, after)) = across_u.edge(u) {
            let s = self.slope((at, v), (side, own.1), p)?;
            let fall = if after { -s.gu } else { s.gu };
            let slack = KNOT_SLACK * (s.speed_u * s.distance);
            if fall > slack + s.speed_u * rounding {
                return Ok(None);
            }
            sure &= fall <= slack;
        }
        if let Some((at, side, after)) = across_v.edge(v) {
            let s = self.slope((u, at), (own.0, side), p)?;
            let fall = if after { -s.gv } else { s.gv };
            let slack = KNOT_SLACK * (s.speed_v * s.distance);
            if fall > slack + s.speed_v * rounding {
                return Ok(None);
            }
            sure &= fall <= slack;
        }
        let u = if closed.0 && u == ud.end() {
            ud.start()
        } else {
            u
        };
        let v = if closed.1 && v == vd.end() {
            vd.start()
        } else {
            v
        };
        let point = self.evaluate(u, v)?;
        let distance = finite((point - p).length())?;
        Ok(Some(Foot {
            u,
            v,
            point,
            distance,
            sure,
        }))
    }
}

/// The feet to choose from: the sure ones, unless others are nearer than all of
/// them by more than the linear tolerance. Then it is those others.
fn trusted(feet: Vec<Foot>, linear: f64) -> Vec<Foot> {
    let (sure, doubtful): (Vec<_>, Vec<_>) = feet.into_iter().partition(|f| f.sure);
    let nearest = sure.iter().fold(f64::INFINITY, |d, f| d.min(f.distance));
    let nearer = |f: &Foot| nearest - f.distance > linear;
    let nearer: Vec<_> = doubtful.into_iter().filter(nearer).collect();
    if nearer.is_empty() { sure } else { nearer }
}

/// Where to look across the edges of a cell in one parameter.
struct Across {
    cell: (f64, f64),
    domain: ParameterRange,
    closed: bool,
}

impl Across {
    fn new(cell: (f64, f64), domain: ParameterRange, closed: bool) -> Self {
        Self {
            cell,
            domain,
            closed,
        }
    }

    /// Where the slope across the edge of the cell that `t` is on must be
    /// looked at, and on which side (`true` for after the cell's end): at `t`
    /// if that is a knot, at the other end of the domain if it is the seam of
    /// a closed direction, nowhere if nothing lies across or `t` is inside.
    fn edge(&self, t: f64) -> Option<(f64, Side, bool)> {
        if t == self.cell.1 {
            if t < self.domain.end() {
                Some((t, Side::After, true))
            } else {
                self.closed
                    .then_some((self.domain.start(), Side::After, true))
            }
        } else if t == self.cell.0 {
            if t > self.domain.start() {
                Some((t, Side::Before, false))
            } else {
                self.closed
                    .then_some((self.domain.end(), Side::Before, false))
            }
        } else {
            None
        }
    }
}

/// The step that lowers the squared distance in one parameter: Newton's where
/// the curvature is positive, else a trial step as long as the cell, down the
/// slope.
fn direction_1d(slope: f64, curvature: f64, width: f64) -> f64 {
    if curvature > 0.0 {
        -slope / curvature
    } else {
        -slope.signum() * width
    }
}

/// The step that lowers the squared distance in both parameters: Newton's
/// where the matrix of curvatures is positive definite, else a trial step
/// down the slope as long as the cell.
fn direction_2d(s: &Slope, (wu, wv): (f64, f64)) -> (f64, f64) {
    let det = s.huu * s.hvv - s.huv * s.huv;
    if s.huu > 0.0 && det > 0.0 {
        (
            -(s.hvv * s.gu - s.huv * s.gv) / det,
            -(s.huu * s.gv - s.huv * s.gu) / det,
        )
    } else {
        let norm = s.gu.hypot(s.gv);
        (-s.gu / norm * wu, -s.gv / norm * wv)
    }
}
