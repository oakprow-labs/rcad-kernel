//! An edge that lies in the carrier of a face and reaches the face: whether it
//! shares a stretch with it, or only points.

use super::NewVertexError;
use crate::{BooleanFault, PointInFace, locate_in_face};
use geometry::{Curve, GeometryError, Point3};
use intersect::{IntersectError, intersect_curve_curve};
use numeric::Tolerance;
use topology::{Body, Edge, Face, Handle};

type EdgeCurve<'a> = dyn Curve + Send + Sync + 'a;

/// Whether `curve`, which reaches `face` of `body` at `contacts`, shares only
/// points with the face. `bounds` are the edges around it.
///
/// The curve is cut where `intersect_curve_curve` has it meet them, at
/// `tolerance`, and no piece may have its middle in the face or on its
/// boundary, judged at `reach`. A contact that no such meeting is strictly
/// within `tolerance` of is made by a stored tolerance alone, and is not taken
/// for a point; nor is anything about a pair that cannot be intersected.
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
        for overlap in found.overlaps() {
            let range = overlap.range_first;
            if !is_short(curve, [range.start(), range.end()], tolerance)? {
                return Ok(false);
            }
            met.extend([range.start(), range.end()]);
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
