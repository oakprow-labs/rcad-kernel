//! Where a spline p-curve crosses a break of its surface.
//!
//! On one span, `coordinate(t) - level` has the sign of the Bernstein
//! polynomial with the values `w_i (c_i - level)`, for the control coordinates
//! `c_i` and weights `w_i`. It has no more roots than those values have changes
//! of sign, so halving until each part has one change or none finds every
//! crossing, however often the p-curve turns.

use geometry::{ParameterRange, Point2};
use nurbs::NurbsCurve2;

/// The most times that a span is halved. Two crossings closer than that, or
/// values all within rounding of the break, move the measure by no more than
/// rounding.
const HALVINGS: usize = 40;

/// The parameters in `(from, to)` where the coordinate that `pick` takes from
/// the control points changes sides of `level`.
pub(crate) fn spline_crossings(
    spline: &NurbsCurve2,
    [from, to]: [f64; 2],
    level: f64,
    pick: fn(&Point2) -> f64,
) -> Vec<f64> {
    let mut ends = vec![from];
    let knots = spline.knots().as_slice();
    ends.extend(knots.iter().copied().filter(|&t| t > from && t < to));
    ends.push(to);
    ends.dedup();
    let mut found = Vec::new();
    for pair in ends.windows(2) {
        // A part that cannot be cut out, for weights too far apart, is left to
        // the steps that look for breaks along every p-curve.
        let part =
            ParameterRange::new(pair[0], pair[1]).map(|range| spline.restrict(range));
        let Ok(Ok(part)) = part else { continue };
        let points = part.control_points().iter().zip(part.weights());
        let values: Vec<f64> = points.map(|(p, w)| w * (pick(p) - level)).collect();
        let size = part.control_points().iter().map(|p| pick(p).abs());
        let heaviest = part.weights().iter().fold(0.0_f64, |m, &w| m.max(w));
        let noise = 64.0 * f64::EPSILON * heaviest * size.fold(level.abs(), f64::max);
        isolate(&values, [pair[0], pair[1]], noise, HALVINGS, &mut found);
    }
    found
}

fn isolate(values: &[f64], [from, to]: [f64; 2], noise: f64, left: usize, found: &mut Vec<f64>) {
    let signs = values.iter().filter(|&&v| v != 0.0).map(|&v| v > 0.0);
    let changes = signs.clone().zip(signs.skip(1)).filter(|(a, b)| a != b);
    let changes = changes.count();
    if changes == 0 || left == 0 || values.iter().all(|v| v.abs() <= noise) {
        return;
    }
    let clear = |v: f64| v.abs() > noise;
    let ends = values.first().zip(values.last());
    let ends = ends.filter(|&(&a, &b)| clear(a) && clear(b) && (a > 0.0) != (b > 0.0));
    if let Some((&first, _)) = ends.filter(|_| changes == 1) {
        found.push(from + (to - from) * root(values, first));
        return;
    }
    let (mut low, mut row) = (Vec::new(), values.to_vec());
    let mut high = Vec::new();
    while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
        low.push(first);
        high.push(last);
        row = row.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    }
    high.reverse();
    let middle = from + 0.5 * (to - from);
    // A crossing where the halves meet has no clear end in either of them.
    if ends.is_some() && low.last().is_some_and(|&v| !clear(v)) {
        found.push(middle);
    }
    isolate(&low, [from, middle], noise, left - 1, found);
    isolate(&high, [middle, to], noise, left - 1, found);
}

/// The one root in `[0, 1]` of the Bernstein polynomial with these values,
/// which is `first` at 0 and has the other sign at 1.
fn root(values: &[f64], first: f64) -> f64 {
    let at = |s: f64| {
        let mut row = values.to_vec();
        for size in (1..row.len()).rev() {
            for i in 0..size {
                row[i] += s * (row[i + 1] - row[i]);
            }
        }
        row[0]
    };
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if at(middle) * first > 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}
