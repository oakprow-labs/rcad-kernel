//! An edge that lies in the carrier of a face and reaches the face: whether it
//! shares a stretch with it, or only points.

use super::{NewVertexError, circles_apart};
use crate::locate::foot_on;
use crate::{BooleanFault, PointInFace, locate_in_face};
use geometry::{Circle, Curve, GeometryError, Point3};
use intersect::{IntersectError, intersect_curve_curve};
use numeric::Tolerance;
use topology::{Body, Edge, Face, Handle};

type EdgeCurve<'a> = dyn Curve + Send + Sync + 'a;

/// Whether `curve`, which reaches `face` of `body` at `contacts`, shares only
/// points with the face. `bounds` are the edges around it.
///
/// The curve may run along none of them. It is cut where
/// `intersect_curve_curve` has it meet them, at `tolerance`, and no piece may
/// have its middle in the face or on its boundary, judged at `reach`. A contact
/// that no such meeting is strictly within `tolerance` of is made by a stored
/// tolerance alone, and is not taken for a point; nor is anything about a pair
/// that cannot be intersected.
pub(super) fn shares_only_points(
    (body, face): (&Body, Handle<Face>),
    curve: &EdgeCurve,
    bounds: &[&Edge],
    contacts: &[Point3],
    tolerance: Tolerance,
    reach: Tolerance,
) -> Result<bool, NewVertexError> {
    let surface = body.faces().get(face)?.surface();
    let mut met = Vec::new();
    for on in bounds {
        let found = match intersect_curve_curve(curve, on.curve(), surface, tolerance) {
            Ok(found) => found,
            Err(IntersectError::BudgetExceeded { .. }) => {
                return Err(NewVertexError::Fault(BooleanFault::BudgetExceeded {}));
            }
            Err(_) => return Ok(false),
        };
        // A stretch is as long as the tolerance or more.
        if !found.overlaps().is_empty() {
            return Ok(false);
        }
        met.extend(found.points().iter().map(|point| point.parameter_first));
    }
    let meetings = met
        .iter()
        .map(|&t| curve.evaluate(t))
        .collect::<Result<Vec<_>, _>>()?;
    let explained = contacts.iter().all(|&contact| {
        meetings
            .iter()
            .any(|&at| at.coincides_with(contact, tolerance))
    });
    if !explained {
        return Ok(false);
    }
    let domain = curve.domain();
    met.extend([domain.start(), domain.end()]);
    met.sort_by(f64::total_cmp);
    for piece in met.windows(2) {
        let ends = [piece[0], piece[1]];
        if is_short(curve, ends, tolerance)? {
            continue;
        }
        let middle = curve.evaluate(0.5 * (ends[0] + ends[1]))?;
        if locate_in_face(body, face, middle, reach)? != PointInFace::Outside {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where the stretches are that a curve shares with a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Shared {
    Nowhere,
    /// Each is inside the face, or along a circle edge of it where the curve is
    /// a circle too and the two are one, strictly.
    InsideOrAlongCircles,
    /// One is along another edge.
    AlongAnother,
}

/// Where `curve` runs in `face` of `body`, or along one of the
/// `bounds` around it, for the guard band or more (`>=`), with the middle of
/// that stretch there at `tolerance` without what an edge stores. A shorter
/// stretch has ends too near to be two vertices. A closed curve that nothing
/// cuts is one stretch, whose ends are one point.
pub(super) fn shared_stretches(
    (body, face): (&Body, Handle<Face>),
    curve: &EdgeCurve,
    bounds: &[&Edge],
    tolerance: Tolerance,
) -> Result<Shared, NewVertexError> {
    let surface = body.faces().get(face)?.surface();
    let domain = curve.domain();
    let mut met = vec![domain.start(), domain.end()];
    for on in bounds {
        let found = match intersect_curve_curve(curve, on.curve(), surface, tolerance) {
            Ok(found) => found,
            Err(IntersectError::BudgetExceeded { .. }) => {
                return Err(NewVertexError::Fault(BooleanFault::BudgetExceeded {}));
            }
            Err(_) => return Ok(Shared::Nowhere),
        };
        met.extend(found.points().iter().map(|point| point.parameter_first));
        for overlap in found.overlaps() {
            let range = overlap.range_first;
            met.extend([range.start(), range.end()]);
        }
    }
    met.sort_by(f64::total_cmp);
    let mut shared = Shared::Nowhere;
    for piece in met.windows(2) {
        let [from, to] = [curve.evaluate(piece[0])?, curve.evaluate(piece[1])?];
        let middle = curve.evaluate(0.5 * (piece[0] + piece[1]))?;
        if [to, middle]
            .iter()
            .all(|&at| (at - from).length() < tolerance.guard_band())
        {
            continue;
        }
        match locate_in_face(body, face, middle, tolerance)? {
            PointInFace::Inside => shared = Shared::InsideOrAlongCircles,
            PointInFace::OnEdge(on) => {
                let on = body.edges().get(on)?.curve();
                if foot_on(on, middle, tolerance)?.coincides_with(middle, tolerance) {
                    // By rounding, a circle that is the tolerance off is within
                    // it at some points.
                    let circles = [curve, on].map(|c| c.as_any().downcast_ref::<Circle>());
                    let one = matches!(circles, [Some(one), Some(two)]
                        if circles_apart(one, two) < tolerance.linear());
                    if !one {
                        return Ok(Shared::AlongAnother);
                    }
                    shared = Shared::InsideOrAlongCircles;
                }
            }
            _ => {}
        }
    }
    Ok(shared)
}

/// Whether the piece of `curve` between two parameters is strictly shorter than
/// the tolerance: its other end and its middle are both that near its start.
fn is_short(
    curve: &EdgeCurve,
    [from, to]: [f64; 2],
    tolerance: Tolerance,
) -> Result<bool, GeometryError> {
    let start = curve.evaluate(from)?;
    Ok(start.coincides_with(curve.evaluate(to)?, tolerance)
        && start.coincides_with(curve.evaluate(0.5 * (from + to))?, tolerance))
}
