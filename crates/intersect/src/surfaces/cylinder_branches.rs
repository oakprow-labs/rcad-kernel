//! Two cylinders with no closed form, where every ruling of the thinner meets
//! the wider: two closed curves, one on each side. On the ruling at the angle
//! `t` of the thinner the wider is met where a quadratic in the height is zero.
//! That is sampled and fitted, and the fit is held near both surfaces by the
//! Bernstein coefficients of its squared distance from each axis, and near the
//! exact curve halfway between samples.

use super::arcs::ranges;
use super::clip::{Allowance, cylinder_reach, in_turn, rounding};
use super::{Path, Piece};
use crate::curve_surface::bernstein::{largest, product};
use crate::curve_surface::{finite, trig};
use crate::{Contact, IntersectError};
use fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, StopReason, approximate_curve,
};
use geometry::{Curve, Cylinder, GeometryError, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

/// The share of the tolerance that a fitted curve keeps to both surfaces, so
/// that its p-curves can take the rest.
const NEAR: f64 = 0.25;

/// The share that it keeps to its samples.
const FIT: f64 = 0.125;

/// The shares that it keeps to the exact curve halfway between two samples: the
/// first, and each next one where a curve or its p-curves cannot be had with the
/// one before. Where the surfaces cross at a flat angle a curve near both can be
/// far along them from the exact one, and past a rim by more than its p-curve
/// can take. With the last it is held to the surfaces alone.
pub(super) const BETWEEN: [f64; 3] = [0.5, 4.0, f64::INFINITY];

/// How many steps a turn is first sampled in.
const STEPS: f64 = 128.0;

/// The most samples of one curve.
const SAMPLES: usize = 32_768;

/// The most interior knots of one curve. Axes a few thousandths of a radian apart
/// have needed over 1,000.
const KNOTS: usize = 2_000;

/// One of the two curves. `side` is 1 or -1, and the point at `t` is on the
/// thinner cylinder at that angle and at the height
/// `(aside - r e.along + side sqrt(s^2 - (r e.across - miss)^2)) / sine`, with
/// `e` the direction out from its axis, `r` its radius and `s` the other one.
#[derive(Clone, Copy)]
pub(super) struct Branch {
    thin: Cylinder,
    wide: Cylinder,
    /// Square to both axes.
    across: Vector3,
    /// Square to `across` and to the wider's axis.
    along: Vector3,
    /// Of the angle between the axes.
    sine: f64,
    cosine: f64,
    /// From the thinner's origin to the wider's, along `across` and `along`.
    miss: f64,
    aside: f64,
    side: f64,
}

/// The two curves of `thin` and `wide`, cut to both patches. `thin` has the
/// smaller radius, and the axes are not parallel.
pub(super) fn pieces(
    thin: &Cylinder,
    wide: &Cylinder,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, IntersectError> {
    if tolerance.is_zero(thin.radius()) {
        return Err(IntersectError::UnsupportedSurface);
    }
    let mut branch = Branch::new(thin, wide)?;
    let (r, s) = (thin.radius(), wide.radius());
    let miss = branch.miss.abs();
    // The surfaces are this far apart, if at all.
    if miss - r - s >= tolerance.linear() {
        return Ok(Vec::new());
    }
    // The farthest ruling of the thinner from the other axis has to be the
    // tolerance or more inside the wider.
    if miss + r - s > -tolerance.linear() {
        return Err(IntersectError::UnsupportedSurface);
    }
    // No ruling's height is found by rooting more than this, and without it
    // every point would be past the ends of the patches.
    finite(s * s)?;
    let size = cylinder_reach(thin) + cylinder_reach(wide);
    let [short, past] = allowances(size, branch.sine, tolerance);
    let start = thin.u_domain().start();
    let breaks: Vec<f64> = branch.breaks().iter().map(|t| t - start).collect();
    let mut pieces = Vec::new();
    for side in [1.0, -1.0] {
        branch.side = side;
        let holds = |t: f64, is_short| branch.holds(start + t, if is_short { short } else { past });
        let near = |a: f64, b: f64| {
            tolerance.is_zero((branch.point(start + b) - branch.point(start + a)).length())
        };
        let firm = |a, b| branch.firm(start + a, start + b, past);
        let shared = Arc::new(branch);
        let found = ranges(breaks.clone(), holds, near, firm).into_iter();
        pieces.extend(found.map(|(from, to)| Piece {
            path: Path::Branch(Arc::clone(&shared)),
            from: start + from,
            to: start + to,
            contact: Contact::Transversal,
        }));
    }
    Ok(pieces)
}

/// What rounding allows the end of an arc: the first where the arc is shorter
/// than the tolerance, and the second for any other, which is never more than
/// half of it, so that a p-curve has the other half.
fn allowances(size: f64, sine: f64, tolerance: Tolerance) -> [Allowance; 2] {
    let short = Allowance::new(size, sine, tolerance);
    let mut past = short;
    past.length = past.length.min(tolerance.linear() / 2.0);
    [short, past]
}

/// How close to both surfaces a fitted curve has to stay, for shapes `size`
/// from the origin of space: its share of the tolerance less what rounding may
/// add, `None` if that leaves nothing (`<=`).
fn nearness(size: f64, tolerance: Tolerance) -> Option<f64> {
    let near = NEAR * tolerance.linear() - rounding(size);
    (near > 0.0).then_some(near)
}

/// How far halfway between samples a curve may be from the exact point (`<=`):
/// the share `between` of the tolerance and what rounding may move that point by
/// along surfaces whose axes are at an angle with the sine `sine`.
fn closeness(between: f64, size: f64, sine: f64, tolerance: Tolerance) -> f64 {
    between * tolerance.linear() + rounding(size) / sine
}

impl Branch {
    fn new(thin: &Cylinder, wide: &Cylinder) -> Result<Self, IntersectError> {
        let (one, two) = (thin.frame(), wide.frame());
        let normal = one.z_axis().cross(two.z_axis());
        let across = normal.normalized()?;
        let along = two.z_axis().cross(across);
        let between = two.origin() - one.origin();
        Ok(Self {
            thin: *thin,
            wide: *wide,
            across,
            along,
            sine: normal.length(),
            cosine: one.z_axis().dot(two.z_axis()),
            miss: finite(between.dot(across))?,
            aside: finite(between.dot(along))?,
            side: 1.0,
        })
    }

    /// The direction out from the thinner's axis at the angle `t`, and the one
    /// it turns towards.
    fn out(&self, t: f64) -> (Vector3, Vector3) {
        let (x, y) = (self.thin.frame().x_axis(), self.thin.frame().y_axis());
        let (sin, cos) = t.sin_cos();
        (x * cos + y * sin, y * cos - x * sin)
    }

    /// The angle of the thinner that is towards `across`.
    fn phase(&self) -> f64 {
        let frame = self.thin.frame();
        let across = self.across;
        across.dot(frame.y_axis()).atan2(across.dot(frame.x_axis()))
    }

    /// How far the ruling at `t` is from the wider's axis, along `across`.
    fn reach(&self, t: f64) -> f64 {
        self.thin.radius() * self.out(t).0.dot(self.across) - self.miss
    }

    /// How far to each side, along `along`, the wider's surface is from there.
    fn half(&self, t: f64) -> f64 {
        let (at, s) = (self.reach(t), self.wide.radius());
        ((s - at) * (s + at)).max(0.0).sqrt()
    }

    fn height(&self, t: f64) -> f64 {
        let round = self.thin.radius() * self.out(t).0.dot(self.along);
        (self.aside - round + self.side * self.half(t)) / self.sine
    }

    pub(super) fn point(&self, t: f64) -> Point3 {
        let frame = self.thin.frame();
        let round = self.out(t).0 * self.thin.radius();
        frame.origin() + round + frame.z_axis() * self.height(t)
    }

    /// The derivative by `t`, where `half` is not 0.
    fn slope(&self, t: f64) -> Vector3 {
        let turning = self.out(t).1 * self.thin.radius();
        let bend = self.reach(t) * turning.dot(self.across) / self.half(t);
        let rise = -turning.dot(self.along) - self.side * bend;
        turning + self.thin.frame().z_axis() * (rise / self.sine)
    }

    /// Whether the point at `t` is inside both patches, up to rounding.
    fn holds(&self, t: f64, allowance: Allowance) -> bool {
        let within = |v: f64, domain: ParameterRange| {
            v >= domain.start() - allowance.length && v <= domain.end() + allowance.length
        };
        let wide = self.wide.frame();
        let up = (self.point(t) - wide.origin()).dot(wide.z_axis());
        let round = self.across * self.reach(t) + self.along * (self.side * self.half(t));
        within(self.height(t), self.thin.v_domain())
            && within(up, self.wide.v_domain())
            && in_turn(&self.thin, self.out(t).0, allowance)
            && in_turn(&self.wide, round, allowance)
    }

    /// Whether an arc that is not short may run from `a` to `b`: it is inside as
    /// it is halfway, or goes past an end only by what `past` allows at both
    /// ends and there.
    fn firm(&self, a: f64, b: f64, past: Allowance) -> bool {
        let middle = a + (b - a) / 2.0;
        let mut exact = past;
        exact.length = 0.0;
        self.holds(middle, exact) || [a, middle, b].iter().all(|&t| self.holds(t, past))
    }

    /// The angles of the thinner where a curve of either side may come to an end
    /// of either patch, or only graze it.
    fn breaks(&self) -> Vec<f64> {
        let (r, s, miss) = (self.thin.radius(), self.wide.radius(), self.miss);
        let (sine, cosine) = (self.sine, self.cosine);
        let mut across = Vec::new();
        // A rim of the thinner: `half` is the height's share of `along` there.
        let heights = self.thin.v_domain();
        for v in [heights.start(), heights.end()] {
            let up = v * sine - self.aside;
            let unit = unit_of(s.max(up.abs()));
            let (r, s, miss, up) = (r / unit, s / unit, miss / unit, up / unit);
            let rest = s * s - miss * miss;
            across.extend(zeros_and_turns([
                rest - up * up - r * r * (1.0 + cosine * cosine) / 2.0,
                2.0 * r * miss,
                -2.0 * up * r * cosine,
                -(r * sine) * (r * sine) / 2.0,
                0.0,
            ]));
        }
        // A rim of the wider, at the height `v` along its axis: there
        // `cosine * half = k + r sin` of the angle from `across`.
        let axis = self.wide.frame().z_axis();
        let base = (self.wide.frame().origin() - self.thin.frame().origin()).dot(axis);
        let heights = self.wide.v_domain();
        for v in [heights.start(), heights.end()] {
            let k = (v + base) * sine - cosine * self.aside;
            let square = cosine * cosine;
            let unit = unit_of(s.max(k.abs()));
            let (r, s, miss, k) = (r / unit, s / unit, miss / unit, k / unit);
            let rest = s * s - miss * miss;
            across.extend(zeros_and_turns([
                square * (rest - r * r / 2.0) - k * k - r * r / 2.0,
                2.0 * square * r * miss,
                -2.0 * k * r,
                (r * sine) * (r * sine) / 2.0,
                0.0,
            ]));
        }
        // A ruling of the wider at the end of its turn meets the thinner where
        // the two are as far along `across`.
        let (turn, frame) = (self.wide.u_domain(), self.wide.frame());
        if turn.length() < TAU {
            for end in [turn.start(), turn.end()] {
                let (sin, cos) = end.sin_cos();
                let out = frame.x_axis() * cos + frame.y_axis() * sin;
                let angle = ((miss + s * out.dot(self.across)) / r).clamp(-1.0, 1.0);
                across.extend([angle.acos(), -angle.acos()]);
            }
        }
        let phase = self.phase();
        let mut breaks: Vec<f64> = across.iter().map(|t| t + phase).collect();
        let turn = self.thin.u_domain();
        if turn.length() < TAU {
            breaks.extend([turn.start(), turn.end()]);
        }
        breaks
    }

    /// The curve from `from` to `to`, `None` if it is shorter than the
    /// tolerance. It keeps the share `between` of the tolerance to the exact
    /// curve halfway between its samples.
    pub(super) fn curve(
        &self,
        from: f64,
        to: f64,
        between: f64,
        tolerance: Tolerance,
    ) -> Result<Option<NurbsCurve>, IntersectError> {
        let steps = (0..=16).map(|i| self.point(from + (to - from) * f64::from(i) / 16.0));
        let steps: Vec<Point3> = steps.collect();
        let length: f64 = steps.windows(2).map(|p| (p[1] - p[0]).length()).sum();
        if to <= from || tolerance.is_zero(length) {
            return Ok(None);
        }
        let size = cylinder_reach(&self.thin) + cylinder_reach(&self.wide);
        let near = nearness(size, tolerance).ok_or(IntersectError::ToleranceNotMet {})?;
        let between = closeness(between, size, self.sine, tolerance);
        let mut samples = self.samples(from, to);
        loop {
            match self.fit(&samples, tolerance) {
                Ok(curve) => {
                    let off = self.off(&curve, near)?;
                    let mut wanted = self.strays(&curve, &samples, between)?;
                    for (pair, wanted) in samples.windows(2).zip(&mut wanted) {
                        *wanted |= off
                            .iter()
                            .any(|span| pair[0] < span[1] && span[0] < pair[1]);
                    }
                    if !wanted.contains(&true) {
                        return Ok(Some(curve));
                    }
                    samples = halved(&samples, &wanted)?;
                }
                Err(FitError::Overflow) => return Err(GeometryError::Overflow.into()),
                Err(FitError::ToleranceNotMet {
                    reason: StopReason::KnotBudget,
                    ..
                }) => return Err(IntersectError::ToleranceNotMet {}),
                // More samples give the fit more places for its knots.
                Err(_) => samples = halved(&samples, &vec![true; samples.len() - 1])?,
            }
        }
    }

    /// Where the curve is first sampled: evenly, and closer about the two
    /// angles where a ruling is nearest to the wider's surface. There the two
    /// curves bend sharply, within about `sqrt(2 gap / r)` radians.
    fn samples(&self, from: f64, to: f64) -> Vec<f64> {
        let count = ((to - from) / TAU * STEPS).ceil().max(8.0);
        let mut samples: Vec<f64> = (0..count as u32)
            .map(|i| from + (to - from) * (f64::from(i) / count))
            .collect();
        for turn in [0.0, PI] {
            let at = self.phase() + turn;
            let gap = self.wide.radius() - self.reach(at).abs();
            let mut step = (2.0 * gap / self.thin.radius()).sqrt() / 4.0;
            while step < TAU / STEPS {
                for near in [at - step, at, at + step] {
                    let near = from + (near - from).rem_euclid(TAU);
                    if near < to {
                        samples.push(near);
                    }
                }
                step *= 2.0;
            }
        }
        samples.push(to);
        samples.sort_by(f64::total_cmp);
        let apart = (to - from) * 1e-9;
        samples.dedup_by(|next, last| *next - *last < apart);
        if let Some(last) = samples.last_mut() {
            *last = to;
        }
        samples
    }

    /// The cubic near the points at `samples`, with the ends and the slopes
    /// there as they are.
    fn fit(&self, samples: &[f64], tolerance: Tolerance) -> Result<NurbsCurve, FitError> {
        let (from, to) = (samples[0], samples[samples.len() - 1]);
        let mut points: Vec<Point3> = samples.iter().map(|&t| self.point(t)).collect();
        let last = points.len() - 1;
        let mut slopes = [self.slope(from), self.slope(to)];
        // A whole turn ends where it starts, to the bit.
        if from + TAU <= to {
            points[last] = points[0];
            slopes[1] = slopes[0];
        }
        let end = |i: usize, at: usize| EndCondition::Fixed {
            position: points[at],
            derivatives: &slopes[i..=i],
        };
        let limits = ApproximationLimits {
            tolerance: FitTolerance::new(FIT * tolerance.linear())?,
            max_interior_knots: KNOTS,
        };
        let fit = approximate_curve(3, samples, &points, end(0, 0), end(1, last), limits)?;
        Ok(fit.curve)
    }

    /// The knot spans where the curve may be further than `near` from either
    /// surface.
    fn off(&self, curve: &NurbsCurve, near: f64) -> Result<Vec<[f64; 2]>, IntersectError> {
        let mut knots = curve.knots().as_slice().to_vec();
        knots.dedup();
        let mut off = Vec::new();
        for span in knots.windows(2) {
            let range = ParameterRange::new(span[0], span[1])?;
            // Weights of 1 cannot be too far apart.
            let piece = curve.restrict(range).map_err(|_| GeometryError::Overflow)?;
            let points = piece.control_points();
            if !(keeps(points, &self.thin, near) && keeps(points, &self.wide, near)) {
                off.push([span[0], span[1]]);
            }
        }
        Ok(off)
    }

    /// For each interval between `samples`, whether the curve is further than
    /// `allowed` (`>`) from the exact point halfway along it.
    fn strays(
        &self,
        curve: &NurbsCurve,
        samples: &[f64],
        allowed: f64,
    ) -> Result<Vec<bool>, IntersectError> {
        let stray = |pair: &[f64]| {
            let middle = pair[0] + (pair[1] - pair[0]) / 2.0;
            Ok((curve.evaluate(middle)? - self.point(middle)).length() > allowed)
        };
        samples.windows(2).map(stray).collect()
    }
}

/// Whether every point of a Bezier piece with these control points and weights
/// of 1 is within `near` of the carrier of `cylinder`. Its squared distance from
/// the axis is a polynomial, which the piece keeps between `(r - near)^2` and
/// `(r + near)^2`.
fn keeps(points: &[Point3], cylinder: &Cylinder, near: f64) -> bool {
    let (frame, r) = (cylinder.frame(), cylinder.radius());
    let row = |axis: Vector3| -> Vec<f64> {
        let from = points.iter().map(|&p| p - frame.origin());
        from.map(|v| v.dot(axis)).collect()
    };
    let (x, y) = (row(frame.x_axis()), row(frame.y_axis()));
    let squares = product(&x, &x).into_iter().zip(product(&y, &y));
    let over: Vec<f64> = squares.map(|(x, y)| x + y - r * r).collect();
    let under: Vec<f64> = over.iter().map(|v| -v).collect();
    let (above, below) = (near * (2.0 * r + near), near * (2.0 * r - near));
    largest(&over, 0.0, above / 8.0) <= above && largest(&under, 0.0, below / 8.0) <= below
}

/// `samples` with the middle of each interval that is `wanted` and of the ones
/// beside it, or `ToleranceNotMet` if that adds none or too many. A fit swings
/// where close samples meet sparse ones, so that the next interval would be wanted
/// only in the next round.
fn halved(samples: &[f64], wanted: &[bool]) -> Result<Vec<f64>, IntersectError> {
    let mut finer = Vec::with_capacity(samples.len() * 2);
    let at = |i: usize| wanted.get(i).copied().unwrap_or(false);
    for (i, pair) in samples.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        finer.push(a);
        let middle = a + (b - a) / 2.0;
        let near = at(i) || at(i + 1) || (i > 0 && at(i - 1));
        if near && a < middle && middle < b {
            finer.push(middle);
        }
    }
    finer.extend(samples.last());
    if finer.len() == samples.len() || finer.len() > SAMPLES {
        return Err(IntersectError::ToleranceNotMet {});
    }
    Ok(finer)
}

/// A power of two near `length`, which is positive. A sum taken in this unit
/// has the same roots as in millimetres, and its products do not overflow,
/// which would lose the cuts and with them whole curves.
fn unit_of(length: f64) -> f64 {
    2f64.powi(length.log2().floor() as i32)
}

/// Where `c + a1 cos t + b1 sin t + a2 cos 2t + b2 sin 2t` changes sign, and
/// where it turns round, which is where it can be zero and not change sign.
fn zeros_and_turns([c, a1, b1, a2, b2]: [f64; 5]) -> Vec<f64> {
    let value = |t: f64| {
        let ((sin, cos), (twice_sin, twice_cos)) = (t.sin_cos(), (2.0 * t).sin_cos());
        c + a1 * cos + b1 * sin + a2 * twice_cos + b2 * twice_sin
    };
    let slope = trig::zeros(b1, -a1, 2.0 * b2, -2.0 * a2).into_iter();
    let mut turns: Vec<f64> = slope.map(|t| t.rem_euclid(TAU)).collect();
    turns.sort_by(f64::total_cmp);
    // Between two places where it turns, all the way round, it changes sign
    // once at the most.
    let mut cuts = turns.clone();
    cuts.extend(turns.first().map(|t| t + TAU));
    turns.extend(trig::sign_changes(&value, &cuts));
    turns
}

// Rules that no result shows on its own: what holds a fit to both surfaces
// and what it is allowed.
#[cfg(test)]
mod tests {
    use super::*;
    use geometry::Frame;
    use nurbs::KnotVector;

    /// A radius of 1 about z and one of `s` about x, the axes meeting.
    fn branch(s: f64) -> Branch {
        branch_between(s, (-10.0, 10.0))
    }

    /// As [`branch`], with the first cylinder between these heights.
    fn branch_between(s: f64, of_thin: (f64, f64)) -> Branch {
        let tolerance = Tolerance::default();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
        let cylinder = |axis, side, radius, (from, to)| {
            let frame = Frame::new(origin, axis, side, tolerance).unwrap();
            let heights = ParameterRange::new(from, to).unwrap();
            let turn = ParameterRange::FULL_TURN;
            Cylinder::new(frame, radius, turn, heights, tolerance).unwrap()
        };
        let thin = cylinder(z, x, 1.0, of_thin);
        Branch::new(&thin, &cylinder(x, z, s, (-10.0, 10.0))).unwrap()
    }

    /// A radius of `r` about z and one of `s` whose axis leans by `angle` to x
    /// and passes `apart` from it.
    fn leaning_branch(r: f64, s: f64, angle: f64, apart: f64) -> Branch {
        let tolerance = Tolerance::default();
        let reach = 3.0 * (r + s) / angle.sin();
        let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
        let cylinder = |miss, axis, radius| {
            let origin = Point3::new(0.0, miss, 0.0);
            let frame = Frame::new(origin, axis, Vector3::new(0.0, 1.0, 0.0), tolerance).unwrap();
            let heights = ParameterRange::new(-reach, reach).unwrap();
            Cylinder::new(frame, radius, ParameterRange::FULL_TURN, heights, tolerance).unwrap()
        };
        let lean = x * angle.sin() + z * angle.cos();
        Branch::new(&cylinder(0.0, z, r), &cylinder(apart, lean, s)).unwrap()
    }

    #[test]
    fn a_fit_that_leaves_either_surface_is_not_accepted() {
        let tolerance = Tolerance::default();
        let branch = branch(2.0);
        let curve = branch.fit(&branch.samples(0.0, TAU), tolerance).unwrap();
        let near = NEAR * tolerance.linear();
        assert!(branch.off(&curve, near).unwrap().is_empty());
        // Moved along one axis it stays on that cylinder and leaves the other.
        for along in [Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0)] {
            let points = curve.control_points().iter();
            let points = points.map(|&p| p + along * (2.0 * near)).collect();
            let knots: KnotVector = curve.knots().clone();
            let moved = NurbsCurve::new(knots, points, curve.weights().to_vec()).unwrap();
            assert!(!branch.off(&moved, near).unwrap().is_empty(), "{along:?}");
        }
    }

    #[test]
    fn a_fit_keeps_an_eighth_of_the_tolerance_to_its_samples() {
        let tolerance = Tolerance::default();
        let eighth = tolerance.linear() / 8.0;
        let branch = branch(2.0);
        // Far more samples than the fit needs, so that it does not go through
        // each of them.
        let samples: Vec<f64> = (0..=2000).map(|i| TAU * f64::from(i) / 2000.0).collect();
        let curve = branch.fit(&samples, tolerance).unwrap();
        let off = |&t: &f64| (curve.evaluate(t).unwrap() - branch.point(t)).length();
        let worst = samples.iter().map(off).fold(0.0, f64::max);
        assert!(worst <= eighth + 1e-13, "{worst}");
        assert!(worst > eighth / 2.0, "{worst}");
    }

    #[test]
    fn a_middle_may_first_be_off_by_half_the_tolerance_and_the_rounding() {
        // A size of `2^10` rounds by `2^-36`, and that over the sine is `2^-26`.
        let tolerance = Tolerance::new(2.0_f64.powi(-16), 1e-9).unwrap();
        let half = 2.0_f64.powi(-17);
        assert_eq!(closeness(BETWEEN[0], 0.0, 1.0, tolerance), half);
        let moved = half + 2.0_f64.powi(-26);
        assert_eq!(
            closeness(BETWEEN[0], 1024.0, 2.0_f64.powi(-10), tolerance),
            moved
        );
    }

    #[test]
    fn a_curve_of_nearly_parallel_cylinders_is_had_with_over_a_thousand_knots() {
        let tolerance = Tolerance::default();
        let branch = leaning_branch(142.8, 143.14, 0.003, 0.29);
        let curve = branch.curve(0.0, TAU, BETWEEN[0], tolerance).unwrap();
        assert!(curve.unwrap().breaks().len() > 1000);
    }

    #[test]
    fn an_interval_strays_where_its_middle_is_over_the_distance_allowed() {
        let branch = branch(2.0);
        let samples = branch.samples(0.0, TAU);
        let curve = branch.fit(&samples, Tolerance::default()).unwrap();
        let middle = samples[10] + (samples[11] - samples[10]) / 2.0;
        let off = (curve.evaluate(middle).unwrap() - branch.point(middle)).length();
        assert!(off > 0.0);
        for (allowed, stray) in [
            (off.next_up(), false),
            (off, false),
            (off.next_down(), true),
        ] {
            let strays = branch.strays(&curve, &samples, allowed).unwrap();
            assert_eq!(strays.len(), samples.len() - 1);
            assert_eq!(strays[10], stray, "{allowed}");
        }
    }

    #[test]
    fn only_the_intervals_wanted_and_those_beside_them_are_halved() {
        let samples = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        let finer = halved(&samples, &[true, false, false, false, true]).unwrap();
        assert_eq!(finer, [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 3.5, 4.0, 4.5, 5.0]);
        // Nothing to add, or no `f64` between two samples, is an end to it.
        assert!(halved(&samples, &[false; 5]).is_err());
        assert!(halved(&[1.0, 1.0_f64.next_up()], &[true]).is_err());
    }

    #[test]
    fn the_first_samples_are_closer_about_the_nearest_rulings() {
        // Both rulings in the plane of the axes' normal are `gap` inside.
        let gap = 1e-4;
        let branch = branch(1.0 + gap);
        let samples = branch.samples(0.0, TAU);
        // A quarter of the width of the bend there, far less than `TAU / STEPS`.
        let step = (2.0 * gap).sqrt() / 4.0;
        for turn in [0.0, PI] {
            let at = (branch.phase() + turn).rem_euclid(TAU);
            for side in [1.0, -1.0] {
                let beside = |&t: &f64| {
                    let out = (side * (t - at)).rem_euclid(TAU);
                    out > 0.0 && out <= step * 1.001
                };
                assert!(samples.iter().any(beside), "{at} {side}: {samples:?}");
            }
        }
    }

    #[test]
    fn an_arc_goes_past_an_end_by_half_the_tolerance_at_the_most() {
        let tolerance = Tolerance::default();
        let t = tolerance.linear();
        // So far off and so close to parallel that rounding is over the
        // tolerance.
        let [short, past] = allowances(1e10, 1e-3, tolerance);
        assert_eq!((short.length, past.length), (t, t / 2.0));
        // And shapes near the origin are allowed only what they round by.
        let [short, past] = allowances(10.0, 1.0, tolerance);
        assert_eq!(
            (short.length, past.length),
            (rounding(10.0), rounding(10.0))
        );
    }

    #[test]
    fn an_interval_of_a_long_arc_is_inside_as_it_is_or_at_all_it_is_judged_by() {
        // The upper curve of radii 1 and 2 at right angles is at the height
        // `sqrt(4 - sin^2 t)`: over 1.9 to about 0.675 from `t = 0`, and
        // inside from there to as far short of a half turn.
        let branch = branch_between(2.0, (0.0, 1.9));
        let mut past = Allowance::new(0.0, 1.0, Tolerance::default());
        past.length = 0.01;
        // Inside halfway, so the ends do not matter.
        assert!(branch.firm(0.6, PI - 0.6, past));
        // Outside halfway: the excess is 0.0062 at 0.65 and 0.0187 at 0.6.
        assert!(branch.firm(0.65, 0.65, past));
        assert!(!branch.firm(0.6, 0.7, past));
        assert!(!branch.firm(0.1, 0.6, past));
    }

    #[test]
    fn a_fitted_curve_keeps_a_quarter_of_the_tolerance_less_rounding() {
        // A quarter of this is `2^-18`, which is what a size of `2^28` rounds
        // by (`<=`).
        let tolerance = Tolerance::new(2.0_f64.powi(-16), 1e-9).unwrap();
        let all = 2.0_f64.powi(28);
        let quarter = 2.0_f64.powi(-18);
        assert_eq!(nearness(0.0, tolerance), Some(quarter));
        let little = 2.0_f64.powi(-20);
        let under = nearness(all * (1.0 - little), tolerance);
        assert_eq!(under, Some(quarter * little));
        assert_eq!(nearness(all, tolerance), None);
        assert_eq!(nearness(all * (1.0 + little), tolerance), None);
    }
}
