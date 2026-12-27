use crate::parameters::distance;
use crate::{FitError, Parameterization};
use geometry::{Point2, Point3, Vector3};
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

/// The cubic through `points` that stays near the straight lines between them,
/// however unevenly they are spaced.
///
/// - It passes through every point to rounding, at the point's
///   [chord-length](Parameterization::CHORD_LENGTH) parameter. Its first and
///   last control points are the end points, bit for bit.
/// - Between two neighbouring points it only moves forward along the line from
///   one to the other, never past either, and it stays within a quarter of
///   their distance from that line. This holds to a rounding error of the whole
///   length and of the largest coordinate.
/// - Its derivative is continuous, and is zero only at a point where the data
///   turns exactly back on itself. Its curvature jumps at the points.
/// - Moving a point changes the shape only as far as two points away on either
///   side, though it changes the parameters everywhere.
/// - It does not depend on the axes.
///
/// It can leave the range of the points, by up to a quarter of a gap at a sharp
/// corner. Where a narrow hairpin turns at a single point, with sides of length
/// `l` whose far ends are `h` apart, it nearly stops and has a curvature of 8 to
/// 24 times `l / h^2`. Points that are closed get no special treatment, so the
/// curve has a kink where it closes.
///
/// For smooth, evenly spaced points use
/// [`interpolate_curve`](crate::interpolate_curve). Its error at degree 3 falls
/// by 16 or more for each doubling of the points, and that of this curve by
/// about 8. With chord-length parameters that also holds for uneven points of a
/// smooth curve; with centripetal ones the error would fall by about 4.
///
/// Merge points that are closer together than the model's tolerance first. The
/// curve follows the direction from each point to the next, which is noise
/// between two points that close, and can bend by the whole quarter of the gaps
/// beside them.
///
/// Fails as [`Parameterization::parameters`], then with [`FitError::Overflow`] if a
/// control point is too large for an `f64`.
pub fn interpolate_curve_local(points: &[Point3]) -> Result<NurbsCurve, FitError> {
    let (knots, control) = local_cubic(points)?;
    let weights = vec![1.0; control.len()];
    Ok(NurbsCurve::new(knots, control, weights)?)
}

/// The same as [`interpolate_curve_local`] for a curve in a surface's parameter
/// space. Distances and the quarter are those of `(u, v)` as given.
pub fn interpolate_curve_local_2d(points: &[Point2]) -> Result<NurbsCurve2, FitError> {
    let flat: Vec<Point3> = points.iter().map(|p| Point3::new(p.u, p.v, 0.0)).collect();
    let (knots, control) = local_cubic(&flat)?;
    let weights = vec![1.0; control.len()];
    let control = control.iter().map(|p| Point2::new(p.x, p.y)).collect();
    Ok(NurbsCurve2::new(knots, control, weights)?)
}

/// The knots and the control points: a Bezier piece for each step, from the
/// tangents at its two points.
fn local_cubic(points: &[Point3]) -> Result<(KnotVector, Vec<Point3>), FitError> {
    let t = Parameterization::CHORD_LENGTH.parameters(points)?;
    let total: f64 = points.windows(2).map(|w| distance(&w[0], &w[1])).sum();
    let directions = points
        .windows(2)
        .map(|w| (w[1] - w[0]).normalized())
        .collect::<Result<Vec<_>, _>>()?;
    let tangents = tangents(&t, &directions);

    let last = points.len() - 1;
    let mut knots = vec![t[0]; 4];
    let mut control = vec![points[0]];
    for i in 0..last {
        // The length of the step as the knots have it. With the distance itself
        // the curve would miss the point by a rounding error of the total.
        let step = (t[i + 1] - t[i]) * total;
        control.push(points[i] + tangents[i] * (step / 3.0));
        control.push(points[i + 1] - tangents[i + 1] * (step / 3.0));
        knots.extend([t[i + 1]; 2]);
    }
    control.push(points[last]);
    knots.extend([t[last]; 2]);
    if !control.iter().all(|p| p.is_finite()) {
        return Err(FitError::Overflow);
    }
    Ok((KnotVector::new(3, knots)?, control))
}

/// The curve's derivative by length at each point, from the unit `directions` of
/// the steps between them.
fn tangents(t: &[f64], directions: &[Vector3]) -> Vec<Vector3> {
    let last = directions.len() - 1;
    let mut tangents = vec![directions[0]; last + 2];
    for i in 1..=last {
        let share = (t[i] - t[i - 1]) / (t[i + 1] - t[i - 1]);
        tangents[i] = inner_tangent(directions[i - 1], directions[i], share);
    }
    // These make the first and the last piece parabolas.
    tangents[0] = directions[0] * 2.0 - tangents[1];
    tangents[last + 1] = directions[last] * 2.0 - tangents[last];
    tangents
}

/// The tangent of the parabola through a point and its two neighbours, where the
/// direction `after` it has this `share` and the one `before` it has the rest.
///
/// At a turn of more than 90 degrees the share is limited, so that the tangent
/// does not point back along either direction. It is then no longer than 1, and
/// at least 0 along both, from which the quarter and the forward movement follow.
fn inner_tangent(before: Vector3, after: Vector3, share: f64) -> Vector3 {
    // At 0 the limits are 0 and 1. Rounding can put the cosine of an exact turn
    // back below -1, where the lower limit would be above the upper one.
    let cosine = before.dot(after).clamp(-1.0, 0.0);
    let most = 1.0 / (1.0 - cosine);
    let share = share.max(-cosine * most).min(most);
    before * (1.0 - share) + after * share
}
