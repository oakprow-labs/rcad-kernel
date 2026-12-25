//! The start of a closed section of one smooth segment.
//!
//! Such a section has no joint to choose between, so its start moves along the curve: to the
//! point nearest to the previous section's start, after moving the two sections' centres
//! together. Without that move, a circle that is the previous one slid sideways, as in an
//! oblique cylinder, would be started half a turn away.

use super::area::moments;
use super::{distance, first_point};
use crate::ConstructError;
use geometry::{Curve, GeometryError, Point3, Side};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsError};

/// How many equal parts of each knot span are looked at for a nearest point before it is
/// refined by Newton's method.
const SAMPLES_PER_SPAN: usize = 8;

/// A point of a curve that is a local minimum of the distance to the target.
#[derive(Debug, Clone, Copy)]
struct Foot {
    parameter: f64,
    point: Point3,
    distance: f64,
}

/// The arc-length centroid of a curve: the integral of `p |p'|` over the integral of `|p'|`.
fn centre(curve: &NurbsCurve) -> Result<Point3, ConstructError> {
    let origin = first_point(curve);
    let sums = moments(curve, origin)?;
    Ok(origin + sums.first * (1.0 / sums.length))
}

/// `(g, g')` for `g(t) = (B(t) - target) . B'(t)`, half the slope of the squared distance, with
/// the derivatives from `side`. `None` where the curve's derivatives are too large for an `f64`,
/// as at the end of a span whose weights are very far apart: the search goes on without them.
fn slope(
    curve: &NurbsCurve,
    t: f64,
    side: Side,
    target: Point3,
) -> Result<Option<(f64, f64)>, ConstructError> {
    let derivatives = match curve.derivatives_from(t, 2, side) {
        Ok(derivatives) => derivatives,
        Err(GeometryError::Overflow) => return Ok(None),
        Err(error) => return Err(error.into()),
    };
    let missing = ConstructError::Geometry(GeometryError::Overflow);
    let velocity = derivatives.get(1).ok_or(missing)?;
    let acceleration = derivatives.get(2).ok_or(missing)?;
    let offset = derivatives.point() - target;
    Ok(Some((
        offset.dot(velocity),
        velocity.dot(velocity) + offset.dot(acceleration),
    )))
}

/// The root of `g` in `[low, high]` given `g(low) < 0 <= g(high)`: Newton's method kept inside
/// a bracket that bisection narrows. `end` is the end of the span, where the derivatives are
/// those from the left.
fn refine(
    curve: &NurbsCurve,
    (mut low, mut high): (f64, f64),
    end: f64,
    target: Point3,
) -> Result<f64, ConstructError> {
    let mut x = 0.5 * (low + high);
    for _ in 0..200 {
        let side = if x >= end { Side::Before } else { Side::After };
        let Some((g, slope)) = slope(curve, x, side, target)? else {
            return Ok(x);
        };
        if g == 0.0 {
            return Ok(x);
        }
        if g < 0.0 {
            low = x;
        } else {
            high = x;
        }
        let newton = x - g / slope;
        let next = if newton > low && newton < high {
            newton
        } else {
            0.5 * (low + high)
        };
        if (next - x).abs() <= 4.0 * f64::EPSILON * x.abs().max(1.0) {
            return Ok(next);
        }
        x = next;
    }
    Ok(x)
}

/// Every local minimum of the distance from `target` to the closed curve, found per knot span
/// (the curve is smooth in each) and at the knots and the seam, nearest first and, among equals,
/// the lowest parameter first.
fn feet(curve: &NurbsCurve, target: Point3) -> Result<Vec<Foot>, ConstructError> {
    let domain = curve.domain();
    let mut knots: Vec<f64> = curve
        .knots()
        .as_slice()
        .iter()
        .copied()
        .filter(|&k| k >= domain.start() && k <= domain.end())
        .collect();
    knots.dedup();
    let mut parameters = Vec::new();
    let mut unavailable = false;
    // `g` from the right at the start of each span and from the left at its end.
    let mut ends = Vec::with_capacity(knots.len());
    for span in knots.windows(2) {
        let (low, high) = (span[0], span[1]);
        let mut before: Option<(f64, f64)> = None;
        let (mut right, mut left) = (0.0, 0.0);
        for s in 0..=SAMPLES_PER_SPAN {
            let t = match s {
                0 => low,
                SAMPLES_PER_SPAN => high,
                _ => low + (high - low) * (s as f64 / SAMPLES_PER_SPAN as f64),
            };
            let side = if s == SAMPLES_PER_SPAN {
                Side::Before
            } else {
                Side::After
            };
            // Where there is no slope, NaN: no comparison with it is true.
            let g = match slope(curve, t, side, target)? {
                Some((g, _)) => g,
                None => {
                    unavailable = true;
                    f64::NAN
                }
            };
            if let Some((t_before, g_before)) = before
                && g_before < 0.0
                && g >= 0.0
            {
                parameters.push(refine(curve, (t_before, t), high, target)?);
            }
            match s {
                0 => right = g,
                SAMPLES_PER_SPAN => left = g,
                _ => {}
            }
            before = Some((t, g));
        }
        ends.push((right, left));
    }
    // At a knot, and across the seam, the distance has a minimum if it falls to the knot and
    // then rises from it.
    for (m, pair) in ends.windows(2).enumerate() {
        if pair[0].1 <= 0.0 && pair[1].0 >= 0.0 {
            parameters.push(knots[m + 1]);
        }
    }
    if let (Some(first), Some(last)) = (ends.first(), ends.last())
        && last.1 <= 0.0
        && first.0 >= 0.0
    {
        parameters.push(domain.start());
    }

    if parameters.is_empty() && unavailable {
        return Err(ConstructError::Geometry(GeometryError::Overflow));
    }
    parameters.sort_by(f64::total_cmp);
    let same = 1e-12 * domain.length();
    let mut feet: Vec<Foot> = Vec::new();
    for parameter in parameters {
        let point = curve.evaluate(parameter)?;
        let foot = Foot {
            parameter,
            point,
            distance: (point - target).length(),
        };
        match feet.last_mut() {
            Some(last) if parameter - last.parameter <= same => {
                if foot.distance < last.distance {
                    *last = foot;
                }
            }
            _ => feet.push(foot),
        }
    }
    feet.sort_by(|a, b| {
        a.distance
            .total_cmp(&b.distance)
            .then(a.parameter.total_cmp(&b.parameter))
    });
    Ok(feet)
}

/// How near to a foot a knot must be to take its place, in linear tolerances (`<`): far over
/// the rounding of a foot, and well inside the tolerance that a start is good to.
const KNOT_FRACTION: f64 = 0.125;

/// Where to start for `foot`: at the nearer end of its knot span if that is within
/// [`KNOT_FRACTION`] of it, and else at the foot itself. The ends of the domain do not count.
///
/// Newton's method finds a foot at a knot only to within rounding, and a start there would leave
/// a span as short as that.
fn start_parameter(curve: &NurbsCurve, foot: Foot, linear: f64) -> Result<f64, ConstructError> {
    let (knots, domain) = (curve.knots().as_slice(), curve.domain());
    let before = knots.iter().rev().find(|&&knot| knot <= foot.parameter);
    let after = knots.iter().find(|&&knot| knot > foot.parameter);
    let (mut parameter, mut nearest) = (foot.parameter, KNOT_FRACTION * linear);
    for &knot in before.into_iter().chain(after) {
        if domain.start() < knot && knot < domain.end() {
            let gap = distance(curve.evaluate(knot)?, foot.point);
            if gap < nearest {
                (parameter, nearest) = (knot, gap);
            }
        }
    }
    Ok(parameter)
}

/// How many times the rounding of a control point each end of a leg at the closing joint can
/// be off. As `loft_solid` judges creases. The author's own estimate, not a proven bound.
const JOINT_ROUNDOFFS: f64 = 64.0;

/// A shorter leg of a control net says nothing about rounding, in linear tolerances (`<`).
const SHORTEST_LEG: f64 = 0.01;

/// The angle that rounding can cause between the tangents where `curve` closes: that many
/// roundings of the largest coordinate over the shorter leg of the control polygon there.
fn joint_rounding(curve: &NurbsCurve, linear: f64) -> f64 {
    let points = curve.control_points();
    let n = points.len();
    let legs = [(0, 1), (n - 2, n - 1)].map(|(a, b)| distance(points[a], points[b]));
    let shortest = legs
        .into_iter()
        .filter(|&leg| leg >= SHORTEST_LEG * linear)
        .fold(f64::INFINITY, f64::min);
    let reach = points.iter().flat_map(|p| [p.x, p.y, p.z]);
    let reach = reach.map(f64::abs).fold(1.0, f64::max);
    JOINT_ROUNDOFFS * f64::EPSILON * reach / shortest
}

/// Starts `curve` at the point nearest to where `previous` starts, with both sections' centres
/// moved together, or at a knot closer to that point than an eighth of the linear tolerance.
/// `Some((curve, parameter))` if it moved, `None` if the start stays: it is within the linear
/// tolerance of that point, or the closing joint is a crease. It is one at the angular
/// tolerance or more, and at [`joint_rounding`] or more (`>=`).
///
/// `AmbiguousStart` if a second point is within the tolerance of the first's distance and at
/// least the linear tolerance away from it.
pub(super) fn line_up_start(
    section: usize,
    previous: &NurbsCurve,
    curve: &NurbsCurve,
    tolerance: Tolerance,
) -> Result<Option<(NurbsCurve, f64)>, ConstructError> {
    let linear = tolerance.linear();
    let (a, b) = (centre(previous)?, centre(curve)?);
    let start = first_point(previous);
    let target = Point3::new(
        start.x + (b.x - a.x),
        start.y + (b.y - a.y),
        start.z + (b.z - a.z),
    );
    let feet = feet(curve, target)?;
    let Some(nearest) = feet.first().copied() else {
        return Ok(None);
    };
    let second = feet[1..]
        .iter()
        .filter(|f| {
            (f.distance - nearest.distance).abs() < linear
                && distance(f.point, nearest.point) >= linear
        })
        .min_by(|x, y| {
            (x.distance - nearest.distance)
                .abs()
                .total_cmp(&(y.distance - nearest.distance).abs())
        })
        .copied();
    let moves = distance(nearest.point, first_point(curve)) >= linear;
    if !moves && second.is_none() {
        return Ok(None);
    }

    let domain = curve.domain();
    let inside = nearest.parameter > domain.start() && nearest.parameter < domain.end();
    let at = match second {
        Some(second) if !inside => second.parameter,
        _ => start_parameter(curve, nearest, linear)?,
    };
    let angular = tolerance.angular().max(joint_rounding(curve, linear));
    // Both are positive, so the tolerance is one.
    let allowing = Tolerance::new(linear, angular).unwrap_or(tolerance);
    match curve.with_start(at, allowing) {
        // A crease at the closing joint fixes the start.
        Err(NurbsError::Crease { .. }) => Ok(None),
        moved => {
            if let Some(second) = second {
                return Err(ConstructError::AmbiguousStart {
                    section,
                    first: nearest.parameter,
                    second: second.parameter,
                    difference: (second.distance - nearest.distance).abs(),
                });
            }
            Ok(Some((moved?, at)))
        }
    }
}
