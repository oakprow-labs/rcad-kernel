use crate::{
    Curve2, GeometryError, NormalCurvatures, NormalScale, ParameterRange, Side, Surface,
    SurfaceDerivatives, Vector2, normal_is_undefined,
};
use numeric::Tolerance;

/// Intervals searched for crossings in each stretch between fixed cuts. Not
/// tied to `samples_per_piece`, so that asking for more samples does not move
/// the cuts.
const CROSSING_INTERVALS: usize = 64;

/// Times the larger magnitude of an axis's domain ends. A parameter this close
/// (or closer) to a line is on the line.
const LINE_SLACK: f64 = 1e-10;

/// Times the larger magnitude of the range's ends. Crossings this close (or
/// closer) are one cut. A hundredth of [`LINE_SLACK`], so that a merged cut
/// stays on its line for paths with slopes up to about 100.
const CUT_SLACK: f64 = 1e-12;

/// Which side of a path in parameter space is meant, looking the way the path
/// runs with `u` to the right and `v` up. The left of a path along `+u` is `+v`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PathSide {
    Left,
    Right,
}

/// One of the two surfaces that meet along a boundary.
#[derive(Clone, Copy)]
pub struct BoundarySide<'a> {
    pub surface: &'a dyn Surface,
    /// The boundary in this surface's parameter space. A path meant to run
    /// along a domain end or a break must stay within `1e-10` of it, relative
    /// to the larger magnitude of the two domain ends.
    pub path: &'a dyn Curve2,
    /// The side of `path` the surface is used on. It picks which one-sided
    /// derivatives count, and the sign of the curvature.
    pub interior: PathSide,
    /// For [`normal_is_undefined`].
    pub scale: NormalScale,
}

/// The sample with the largest value, and where on the boundary it was.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WorstSample {
    pub value: f64,
    pub parameter: f64,
}

/// The outcome of [`curvature_mismatch`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurvatureMismatch {
    /// In 1/mm. The first such sample if several tie. `None` if nothing could
    /// be compared, as along a collapsed side. `None` is not a match.
    pub worst: Option<WorstSample>,
    /// Samples compared.
    pub compared: usize,
    /// Samples left out because a surface had no normal there, or a path had
    /// no direction, on either side.
    pub skipped: usize,
}

/// The largest difference in normal curvature between two surfaces along a
/// shared boundary, at sample points.
///
/// Zero, with matching positions and tangent planes, is G2. The result is a
/// sampled maximum, so it can be too small, and it does not bound the
/// difference between samples.
///
/// # Matching
///
/// The paths share one parameter, as the p-curves of an edge do:
/// `S_a(p_a(t)) = S_b(p_b(t))` within `tolerance.linear()` for every `t` in
/// `range`. So both run the same way. Both path domains must contain `range`;
/// they need not be equal.
///
/// # Samples
///
/// `range` is cut where either path has a break and where either path crosses
/// a break of its surface. Each piece gets `samples_per_piece` evenly spaced
/// samples, both ends included, taken from inside the piece. A cut is
/// therefore sampled twice, once from each piece. Below 2 counts as 2. Going
/// from `n` to `2n - 1` keeps every sample, so the result cannot get smaller.
/// Few samples can miss a peak, and on a closed boundary can miss that the
/// paths run opposite ways; 16 or more is sensible.
///
/// A path that crosses a break and comes back within one of 64 intervals is
/// not cut there, though its samples are still taken in the right place. Lines
/// closer together than `1e-10` times the larger magnitude of a domain's ends
/// are not told apart.
///
/// # Needs G1
///
/// Directions are matched by their angle from the boundary. Where the
/// surfaces meet at a crease the number is still defined but says nothing
/// about smoothness: two faces of a box give 0. Check the normals as well.
/// G2 needs both.
///
/// # Other points
///
/// - The same surface may be used twice: with two paths for a seam, or with
///   one path and both sides for a line inside a surface.
/// - A sample where either surface has no normal by
///   [`normal_is_undefined`], or where either path has no direction, is left
///   out and counted in `skipped`. The gap check comes first, since two
///   surfaces must meet at a pole too.
/// - Swapping `a` and `b` gives an equal result.
/// - A surface used on the same side of its path as the other is taken with
///   its normal reversed, so that a surface and its inside-out copy measure
///   the same. A surface folded back on itself does not measure 0.
///
/// # Errors
///
/// The first failure wins:
///
/// 1. [`GeometryError::ParameterOutOfDomain`] for `range.start()` against
///    `a`'s path then `b`'s, then `range.end()` likewise.
/// 2. Errors from evaluating the paths while cutting.
/// 3. Per sample, in ascending `t`: errors of the path and
///    [`Surface::derivatives_from`] for `a`, then `b` (a path that leaves its
///    surface's domain gives `ParameterOutOfDomain`); then
///    [`GeometryError::BoundaryGap`] if the points are not strictly less than
///    `tolerance.linear()` apart; then, if neither side is skipped,
///    [`GeometryError::Overflow`].
///
/// # Example
///
/// A plane tangent to a cylinder along a line of it: both are straight along
/// the line, and the cylinder bends by `1/r` across it.
///
/// ```
/// use rcad_geometry::{
///     BoundarySide, Cylinder, Frame, Line2, NormalScale, ParameterRange, PathSide, Plane,
///     Point2, Point3, Vector2, Vector3, curvature_mismatch,
/// };
/// use numeric::Tolerance;
///
/// let tol = Tolerance::default();
/// let r = 2.0;
/// let range = |a, b| ParameterRange::new(a, b).unwrap();
/// let frame = Frame::new(
///     Point3::new(0.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0), tol,
/// ).unwrap();
/// let cylinder = Cylinder::new(frame, r, range(-1.0, 1.0), range(0.0, 1.0), tol).unwrap();
/// // The line `u = 0` of the cylinder, `(r, 0, v)`. A plane at `x = r` with
/// // its normal outwards and its `u` axis up has the same line at `v = 0`.
/// let tangent = Frame::new(
///     Point3::new(r, 0.0, 0.0), Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0), tol,
/// ).unwrap();
/// let plane = Plane::new(tangent, range(0.0, 1.0), range(-1.0, 1.0), tol).unwrap();
/// let on_cylinder = Line2::new(Point2::new(0.0, 0.0), Vector2::new(0.0, 1.0), range(0.0, 1.0)).unwrap();
/// let on_plane = Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), range(0.0, 1.0)).unwrap();
/// let a = BoundarySide {
///     surface: &cylinder,
///     path: &on_cylinder,
///     interior: PathSide::Right,
///     scale: NormalScale::new(r, r, 1.0).unwrap(),
/// };
/// let b = BoundarySide {
///     surface: &plane,
///     path: &on_plane,
///     interior: PathSide::Left,
///     scale: NormalScale::new(r, 1.0, 1.0).unwrap(),
/// };
/// let found = curvature_mismatch(&a, &b, range(0.0, 1.0), 16, tol).unwrap();
/// assert!((found.worst.unwrap().value - 1.0 / r).abs() < 1e-12);
/// ```
pub fn curvature_mismatch(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    samples_per_piece: usize,
    tolerance: Tolerance,
) -> Result<CurvatureMismatch, GeometryError> {
    let mut found = CurvatureMismatch {
        worst: None,
        compared: 0,
        skipped: 0,
    };
    for_each_sample(a, b, range, samples_per_piece, 2, |sample| {
        let gap_vector = sample.a.point() - sample.b.point();
        if !sample.a.point().coincides_with(sample.b.point(), tolerance) {
            return Err(GeometryError::BoundaryGap {
                parameter: sample.t,
                gap: gap_vector.length(),
            });
        }
        let undefined =
            |side: &BoundarySide, d: &SurfaceDerivatives| match (d.get(1, 0), d.get(0, 1)) {
                (Some(su), Some(sv)) => {
                    normal_is_undefined(su.cross(sv).length(), &side.scale, tolerance.linear())
                }
                _ => true,
            };
        if undefined(a, &sample.a)
            || undefined(b, &sample.b)
            || sample.a_direction == Vector2::ZERO
            || sample.b_direction == Vector2::ZERO
        {
            found.skipped += 1;
            return Ok(());
        }
        let curvature_a = NormalCurvatures::new(&sample.a, sample.a_direction)?;
        let mut curvature_b = NormalCurvatures::new(&sample.b, sample.b_direction)?;
        // Crossing the boundary leaves `b` against its own inward direction,
        // so the normals agree when the surfaces are on opposite sides of
        // their paths, and are opposite when both are on the same side.
        if a.interior == b.interior {
            curvature_b = curvature_b.reversed();
        }
        let difference = curvature_a.largest_difference(curvature_b);
        if !difference.is_finite() {
            return Err(GeometryError::Overflow);
        }
        found.compared += 1;
        if found.worst.is_none_or(|worst| difference > worst.value) {
            found.worst = Some(WorstSample {
                value: difference,
                parameter: sample.t,
            });
        }
        Ok(())
    })?;
    Ok(found)
}

/// One sample on the boundary: both surfaces' derivatives to the order the
/// sampler was asked for, and the first derivative of each path.
pub(crate) struct Sample {
    pub(crate) t: f64,
    pub(crate) a: SurfaceDerivatives,
    pub(crate) b: SurfaceDerivatives,
    pub(crate) a_direction: Vector2,
    pub(crate) b_direction: Vector2,
}

/// The lines of one axis of a surface: its domain ends and breaks, in order.
/// A column is the interval between two neighbouring lines.
struct Axis {
    lines: Vec<f64>,
    /// The larger magnitude of the domain ends.
    scale: f64,
}

impl Axis {
    fn new(domain: ParameterRange, breaks: Vec<f64>) -> Self {
        let mut inside: Vec<f64> = breaks
            .into_iter()
            .filter(|&c| domain.start() < c && c < domain.end())
            .collect();
        inside.sort_by(f64::total_cmp);
        inside.dedup();
        let mut lines = vec![domain.start()];
        lines.extend(inside);
        lines.push(domain.end());
        Self {
            lines,
            scale: domain.start().abs().max(domain.end().abs()),
        }
    }

    fn slack(&self) -> f64 {
        LINE_SLACK * self.scale
    }

    fn columns(&self) -> usize {
        self.lines.len() - 1
    }

    /// The column of a piece, from the path's value `x` at its midpoint.
    /// `inward` is the interior direction's component on this axis, used
    /// where the path runs along a line.
    fn column(
        &self,
        x: f64,
        inward: impl FnOnce() -> Result<f64, GeometryError>,
    ) -> Result<usize, GeometryError> {
        let last = self.columns() - 1;
        let slack = self.slack();
        let Some(line) = self.lines.iter().position(|&l| (x - l).abs() <= slack) else {
            let below = self.lines.iter().rposition(|&l| l < x);
            return Ok(below.map_or(0, |i| i.min(last)));
        };
        Ok(if line == 0 {
            0
        } else if line == self.columns() {
            last
        } else if inward()? < 0.0 {
            line - 1
        } else {
            line
        })
    }

    /// The parameter to evaluate at, and the side to take, for a path value
    /// `x` in the piece's column `column`.
    fn settle(&self, column: usize, x: f64) -> (f64, Side) {
        let slack = self.slack();
        let holds = |c: usize| self.lines[c] - slack <= x && x <= self.lines[c + 1] + slack;
        let mut column = column;
        if !holds(column) {
            // The search missed a crossing: use the column that holds `x`,
            // the upper one on a line.
            let upper = self.lines[..self.columns()].iter().rposition(|&l| l <= x);
            column = upper.unwrap_or(0);
            if !holds(column) {
                return (x, Side::After);
            }
        }
        let (low, high) = (self.lines[column], self.lines[column + 1]);
        let x = x.clamp(low, high);
        (x, if x == high { Side::Before } else { Side::After })
    }
}

/// A side with its two axes.
struct Prepared<'a> {
    side: &'a BoundarySide<'a>,
    u: Axis,
    v: Axis,
}

impl<'a> Prepared<'a> {
    fn new(side: &'a BoundarySide<'a>) -> Self {
        Self {
            side,
            u: Axis::new(side.surface.u_domain(), side.surface.u_breaks()),
            v: Axis::new(side.surface.v_domain(), side.surface.v_breaks()),
        }
    }

    /// The parameters where this side's path crosses a break of its surface,
    /// between `low` and `high`, each the upper end of a bracket.
    fn crossings(
        &self,
        low: f64,
        high: f64,
        bracket: f64,
        into: &mut Vec<f64>,
    ) -> Result<(), GeometryError> {
        let path = self.side.path;
        let mut points = Vec::with_capacity(CROSSING_INTERVALS + 1);
        for k in 0..=CROSSING_INTERVALS {
            let t = if k == CROSSING_INTERVALS {
                high
            } else {
                (low + (high - low) * (k as f64 / CROSSING_INTERVALS as f64)).clamp(low, high)
            };
            points.push((t, path.evaluate(t)?));
        }
        for (axis, pick) in [
            (
                &self.u,
                (|p: crate::Point2| p.u) as fn(crate::Point2) -> f64,
            ),
            (&self.v, |p| p.v),
        ] {
            let slack = axis.slack();
            for &line in &axis.lines[1..axis.columns()] {
                let mut previous: Option<(f64, bool)> = None;
                for &(t, p) in &points {
                    let x = pick(p);
                    if (x - line).abs() <= slack {
                        continue;
                    }
                    let below = x < line;
                    if let Some((before, was_below)) = previous
                        && was_below != below
                    {
                        let mut lo = before;
                        let mut hi = t;
                        while hi - lo > bracket {
                            let mid = lo + (hi - lo) * 0.5;
                            if mid <= lo || mid >= hi {
                                break;
                            }
                            if (pick(path.evaluate(mid)?) < line) == was_below {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        into.push(hi);
                    }
                    previous = Some((t, below));
                }
            }
        }
        Ok(())
    }

    /// The columns for the piece `[start, end]`.
    fn columns(&self, start: f64, end: f64) -> Result<(usize, usize), GeometryError> {
        let path = self.side.path;
        let middle = start + (end - start) * 0.5;
        let p = path.evaluate(middle)?;
        let inward = || -> Result<Vector2, GeometryError> {
            let slope = path.derivatives(middle, 1)?.get(1).unwrap_or(Vector2::ZERO);
            // A path may have no speed at its midpoint, so on each axis the
            // step from one end of the piece to the other is used instead
            // where it is the larger.
            let (from, to) = (path.evaluate(start)?, path.evaluate(end)?);
            let larger = |speed: f64, step: f64| {
                let moved = speed * (end - start);
                if step.abs() > moved.abs() {
                    step
                } else {
                    moved
                }
            };
            let slope = Vector2::new(
                larger(slope.u, to.u - from.u),
                larger(slope.v, to.v - from.v),
            );
            Ok(match self.side.interior {
                PathSide::Left => Vector2::new(-slope.v, slope.u),
                PathSide::Right => Vector2::new(slope.v, -slope.u),
            })
        };
        let u = self.u.column(p.u, || Ok(inward()?.u))?;
        let v = self.v.column(p.v, || Ok(inward()?.v))?;
        Ok((u, v))
    }

    fn sample(
        &self,
        t: f64,
        columns: (usize, usize),
        last: bool,
        order: usize,
    ) -> Result<(SurfaceDerivatives, Vector2), GeometryError> {
        let path = self.side.path;
        let p = path.evaluate(t)?;
        let side = if last { Side::Before } else { Side::After };
        let direction = path
            .derivatives_from(t, 1, side)?
            .get(1)
            .unwrap_or(Vector2::ZERO);
        let (u, u_side) = self.u.settle(columns.0, p.u);
        let (v, v_side) = self.v.settle(columns.1, p.v);
        let d = self
            .side
            .surface
            .derivatives_from(u, v, order, u_side, v_side)?;
        Ok((d, direction))
    }
}

/// Calls `each` for every sample, in ascending `t`. The surfaces are
/// differentiated to `order`; [`curvature_mismatch`] needs 2, and a measure
/// that only needs normals asks for 1.
pub(crate) fn for_each_sample(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    samples_per_piece: usize,
    order: usize,
    mut each: impl FnMut(&Sample) -> Result<(), GeometryError>,
) -> Result<(), GeometryError> {
    for end in [range.start(), range.end()] {
        a.path.domain().check(end)?;
        b.path.domain().check(end)?;
    }
    let (a, b) = (Prepared::new(a), Prepared::new(b));

    let range_scale = range.start().abs().max(range.end().abs());
    let slack = CUT_SLACK * range_scale;
    let bracket = slack / 1000.0;

    // Cuts that are fixed: the ends and both paths' own breaks.
    let mut fixed = vec![range.start(), range.end()];
    for path in [a.side.path, b.side.path] {
        fixed.extend(
            path.breaks()
                .into_iter()
                .filter(|&t| range.start() < t && t < range.end()),
        );
    }
    fixed.sort_by(f64::total_cmp);
    fixed.dedup();

    // Cuts found: where a path crosses a break of its surface.
    let mut crossings = Vec::new();
    for pair in fixed.windows(2) {
        a.crossings(pair[0], pair[1], bracket, &mut crossings)?;
        b.crossings(pair[0], pair[1], bracket, &mut crossings)?;
    }
    crossings.sort_by(f64::total_cmp);
    let mut cuts = fixed.clone();
    let mut kept: Option<f64> = None;
    for c in crossings {
        let near_fixed = fixed.iter().any(|&f| (c - f).abs() <= slack);
        let near_kept = kept.is_some_and(|k| c - k <= slack);
        if !near_fixed && !near_kept {
            cuts.push(c);
            kept = Some(c);
        }
    }
    cuts.sort_by(f64::total_cmp);

    let count = samples_per_piece.max(2);
    for piece in cuts.windows(2) {
        let (start, end) = (piece[0], piece[1]);
        let a_columns = a.columns(start, end)?;
        let b_columns = b.columns(start, end)?;
        for i in 0..count {
            let t = if i == 0 {
                start
            } else if i == count - 1 {
                end
            } else {
                (start + (end - start) * (i as f64 / (count - 1) as f64)).clamp(start, end)
            };
            let last = i == count - 1;
            let (da, a_direction) = a.sample(t, a_columns, last, order)?;
            let (db, b_direction) = b.sample(t, b_columns, last, order)?;
            each(&Sample {
                t,
                a: da,
                b: db,
                a_direction,
                b_direction,
            })?;
        }
    }
    Ok(())
}
