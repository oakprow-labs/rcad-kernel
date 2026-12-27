//! Where a spline p-curve crosses a break of its surface.
//!
//! On one span, `coordinate(t) - level` has the sign of the Bernstein
//! polynomial with the values `w_i (c_i - level)`, for the control coordinates
//! `c_i` and weights `w_i`. It has no more roots than those values have changes
//! of sign, so halving until each part has one change or none finds where the
//! coordinate changes sides, however often the p-curve turns. Crossings closer
//! together than rounding tells apart are not told apart.

use geometry::{ParameterRange, Point2};
use nurbs::NurbsCurve2;

/// The most times that a span is halved. Two crossings closer than that, or
/// values all within rounding of the break, move the measure by no more than
/// rounding.
const HALVINGS: usize = 40;

/// The parameters in `(from, to)` where the coordinate that `pick` takes from
/// the control points changes sides of `level`. No knot is inside `(from, to)`.
///
/// Finds nothing if that part cannot be cut out, for weights too far apart: it
/// is left to the steps that look for breaks along every p-curve.
pub(crate) fn spline_crossings(
    spline: &NurbsCurve2,
    [from, to]: [f64; 2],
    level: f64,
    pick: fn(&Point2) -> f64,
) -> Vec<f64> {
    let mut found = Vec::new();
    let part = ParameterRange::new(from, to).map(|range| spline.restrict(range));
    let Ok(Ok(part)) = part else { return found };
    let points = part.control_points().iter().zip(part.weights());
    let values: Vec<f64> = points.map(|(p, w)| w * (pick(p) - level)).collect();
    let size = part.control_points().iter().map(|p| pick(p).abs());
    let heaviest = part.weights().iter().fold(0.0_f64, |m, &w| m.max(w));
    let noise = 64.0 * f64::EPSILON * heaviest * size.fold(level.abs(), f64::max);
    let mut sides = Vec::new();
    isolate(&values, [from, to], noise, HALVINGS, &mut sides);
    // The values at the ends are those of the curve there, so any that is not
    // zero tells a side, and a crossing can be close to an end.
    let ends = values.first().zip(values.last());
    let Some((&first, &last)) = ends else {
        return found;
    };
    if first != 0.0 && sides.first().is_none_or(|&(t, _)| t > from) {
        sides.insert(0, (from, first > 0.0));
    }
    if last != 0.0 && sides.last().is_none_or(|&(t, _)| t < to) {
        sides.push((to, last > 0.0));
    }
    // Each crossing is found on the whole part, to the rounding of its values:
    // the integrand can jump at the break, so a cut costs what the coordinate
    // there is off it by.
    let along = |t: f64| (t - from) / (to - from);
    for pair in sides.windows(2) {
        let [(a, above), (b, then)] = [pair[0], pair[1]];
        if above != then {
            let s = root(&values, [along(a), along(b)], above);
            found.push(from + (to - from) * s);
        }
    }
    found
}

/// Adds to `sides`, in order, parameters where the values are clearly off the
/// break, and whether they are above it. No two that follow each other have
/// more than one change of sides between them.
fn isolate(
    values: &[f64],
    [from, to]: [f64; 2],
    noise: f64,
    left: usize,
    sides: &mut Vec<(f64, bool)>,
) {
    let clear = |v: f64| v.abs() > noise;
    let signs = values.iter().filter(|&&v| v != 0.0).map(|&v| v > 0.0);
    let changes = signs.clone().zip(signs.skip(1)).filter(|(a, b)| a != b);
    let changes = changes.count();
    let ends = values.first().copied().zip(values.last().copied());
    let Some((first, last)) = ends else { return };
    let one = changes == 1 && clear(first) && clear(last) && (first > 0.0) != (last > 0.0);
    let middle = from + 0.5 * (to - from);
    if !one && changes > 0 && left > 0 && values.iter().any(|&v| clear(v)) {
        let (mut low, mut row) = (Vec::new(), values.to_vec());
        let mut high = Vec::new();
        while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
            low.push(first);
            high.push(last);
            row = row.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        }
        high.reverse();
        isolate(&low, [from, middle], noise, left - 1, sides);
        isolate(&high, [middle, to], noise, left - 1, sides);
        return;
    }
    // The middle stands for a part with both ends on the break.
    let samples = [(from, first), (middle, at(values, 0.5)), (to, last)];
    let samples = samples.into_iter().filter(|&(_, v)| clear(v));
    sides.extend(samples.map(|(t, v)| (t, v > 0.0)));
}

/// The value at `s` of the Bernstein polynomial with these values.
fn at(values: &[f64], s: f64) -> f64 {
    let mut row = values.to_vec();
    for size in (1..row.len()).rev() {
        for i in 0..size {
            row[i] += s * (row[i + 1] - row[i]);
        }
    }
    row[0]
}

/// Where in `[low, high]` the Bernstein polynomial with these values changes
/// sides, which it does once: it is positive at `low` if `above`.
fn root(values: &[f64], [mut low, mut high]: [f64; 2], above: bool) -> f64 {
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if (at(values, middle) > 0.0) == above {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nurbs::KnotVector;

    /// At a break at `2^20` a value of up to about `1.5e-8` is within rounding.
    /// An end that is past the break by less than that still tells a side.
    #[test]
    fn a_crossing_before_an_end_within_rounding_of_the_break_is_found() {
        let level = 2.0_f64.powi(20);
        let [under, over] = [0.5, 2.0_f64.powi(-27)];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            Point2::new(level - under, 0.0),
            Point2::new(level + over, 1.0),
        ];
        let line = NurbsCurve2::new(knots, points, vec![1.0; 2]).unwrap();
        let found = spline_crossings(&line, [0.0, 1.0], level, |p| p.u);
        let exact = under / (under + over);
        assert!(
            matches!(found[..], [t] if (t - exact).abs() < 1e-15),
            "{found:?}, exact {exact}"
        );
    }
}
