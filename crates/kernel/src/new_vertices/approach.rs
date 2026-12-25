//! Where two edges pass within a tolerance of each other, whether or not either
//! crosses a face there.

use super::NewVertexError;
use super::merge::coincide;
use crate::face_pairs::Extent;
use crate::locate::{foot_on, parameter_on};
use geometry::{Curve, Line};
use numeric::Tolerance;
use nurbs::NurbsCurve;

type EdgeCurve<'a> = dyn Curve + Send + Sync + 'a;

/// The parts of a curve that turns, each searched on its own: at least this
/// many, and for a spline this many for each control point.
const PARTS: usize = 64;
const PARTS_PER_POINT: usize = 8;

/// The golden section.
const CUT: f64 = 0.618_033_988_749_894_9;

/// The parameters on `one` and on `other` where they pass strictly within
/// `reach` of each other: a pair for each place where the distance is least.
///
/// The distance from a point to a segment changes convexly along a line, so a
/// line has one least place. A curve that turns is looked at in parts.
pub(super) fn passes(
    one: &EdgeCurve,
    other: &EdgeCurve,
    reach: Tolerance,
) -> Result<Vec<(f64, f64)>, NewVertexError> {
    let around = |curve: &EdgeCurve| -> Result<Extent, NewVertexError> {
        Ok(Extent {
            bounds: curve.bounding_box()?,
            tolerance: reach.linear(),
        })
    };
    if !around(one)?.can_meet(&around(other)?) {
        return Ok(Vec::new());
    }
    // Walk the curve that turns, if only one does: its parts are what matter.
    let swapped = one.as_any().is::<Line>() && !other.as_any().is::<Line>();
    let (walked, onto) = if swapped { (other, one) } else { (one, other) };
    let gap = |t: f64| -> Result<f64, NewVertexError> {
        let point = walked.evaluate(t)?;
        Ok((point - foot_on(onto, point, reach)?).length())
    };
    let mut found = Vec::new();
    for (low, high) in low_parts(walked, &gap)? {
        let t = lowest(&gap, low, high)?;
        let point = walked.evaluate(t)?;
        if coincide(point, foot_on(onto, point, reach)?, reach)? {
            let s = parameter_on(onto, point, reach)?;
            found.push(if swapped { (s, t) } else { (t, s) });
        }
    }
    Ok(found)
}

/// The stretches of the domain that each hold a place where `gap` is least.
fn low_parts(
    curve: &EdgeCurve,
    gap: &impl Fn(f64) -> Result<f64, NewVertexError>,
) -> Result<Vec<(f64, f64)>, NewVertexError> {
    let domain = curve.domain();
    let any = curve.as_any();
    if any.is::<Line>() {
        return Ok(vec![(domain.start(), domain.end())]);
    }
    let parts = any.downcast_ref::<NurbsCurve>().map_or(PARTS, |spline| {
        PARTS.max(PARTS_PER_POINT * spline.control_points().len())
    });
    let at: Vec<f64> = (0..parts)
        .map(|i| domain.start() + domain.length() * i as f64 / parts as f64)
        .chain([domain.end()])
        .collect();
    let gaps = at.iter().map(|&t| gap(t)).collect::<Result<Vec<_>, _>>()?;
    Ok((0..=parts)
        .filter_map(|i| {
            let (before, after) = (i.saturating_sub(1), (i + 1).min(parts));
            let least = gaps[i] <= gaps[before] && gaps[i] <= gaps[after];
            least.then_some((at[before], at[after]))
        })
        .collect())
}

/// Where `gap` is least between `low` and `high`, if it falls and then rises
/// there.
fn lowest(
    gap: &impl Fn(f64) -> Result<f64, NewVertexError>,
    mut low: f64,
    mut high: f64,
) -> Result<f64, NewVertexError> {
    // Enough cuts to close any domain to the last bits of an `f64`.
    for _ in 0..80 {
        let (a, b) = (high - CUT * (high - low), low + CUT * (high - low));
        if gap(a)? <= gap(b)? {
            high = b;
        } else {
            low = a;
        }
    }
    Ok(0.5 * (low + high))
}
