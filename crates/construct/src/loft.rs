//! Lofted surfaces: a spline surface through a row of sections.
//!
//! Every column of control points is interpolated through the sections in
//! weighted coordinates `(w x, w y, w z, w)`, with one set of parameters and
//! one knot vector across `v` for the whole loft (*The NURBS Book*, section
//! 9.2). The sections are made compatible first, once per segment.
use crate::loft_ends::{self, EndRows};
use crate::{
    CollapsedSides, CompatibleCurve, ConstructError, DomainMap, LoftEnds, make_compatible,
};
use fit::{Parameterization, interpolate_control_points, interpolation_knots};
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{MAX_DEGREE, NurbsCurve, NurbsSurface};
use std::ops::RangeInclusive;

/// How a loft is fitted across its sections.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct LoftOptions {
    /// The degree across the sections. `None`: `min(3, sections - 1)`. A
    /// degree given must satisfy `1 <= degree <= sections - 1` and be at most
    /// `nurbs::MAX_DEGREE`. With end derivatives (see
    /// [`loft_with_ends`](crate::loft_with_ends)) each one is a condition too,
    /// in the piece it touches.
    pub degree: Option<usize>,
    /// How the sections are given their `v`. Default: centripetal.
    pub parameterization: Parameterization,
}

impl LoftOptions {
    /// Sets the degree across the sections.
    #[must_use]
    pub fn with_degree(mut self, degree: usize) -> Self {
        self.degree = Some(degree);
        self
    }

    /// Sets how the sections are given their `v`.
    #[must_use]
    pub fn with_parameterization(mut self, parameterization: Parameterization) -> Self {
        self.parameterization = parameterization;
        self
    }
}

/// A surface through sections: one or more [`LoftPiece`]s, in order.
///
/// The sections flagged sharp are the creases between pieces; a loft with none
/// is one piece.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Loft {
    pieces: Vec<LoftPiece>,
}

impl Loft {
    /// The pieces, in order, from the first section to the last. Neighbouring
    /// pieces share their boundary: the last section of one is the first of the
    /// next. Never empty.
    pub fn pieces(&self) -> &[LoftPiece] {
        &self.pieces
    }
}

/// The part of a loft between two sharp sections, or between an end and a
/// sharp section.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct LoftPiece {
    /// One surface per segment, in segment order. `u` is the compatible
    /// curves' parameter (section 0's domain for that segment); `v` runs over
    /// `[0, 1]` across the piece's sections. Net index `i * n_v + j`; the first
    /// and last `j` are the first and last sections' points and weights,
    /// copied.
    pub surfaces: Vec<NurbsSurface>,
    /// The `v` of each of the piece's sections, shared by every surface: first
    /// exactly 0.0, last exactly 1.0, strictly increasing.
    pub parameters: Vec<f64>,
    /// `[section][segment]`: the curves the piece passes through, as
    /// [`make_compatible`] returned them, with the joints between segments (and
    /// the seam of a closed section) made exact.
    pub sections: Vec<Vec<CompatibleCurve>>,
    /// Which sides of the piece are a single point: the first section (`v =
    /// 0`) when it was given as a point, the last (`v = 1`) likewise. Every row
    /// of control points of such a side is that one point.
    pub collapsed: CollapsedSides,
}

/// One section of a loft: the curves of its segments, or a point, and whether
/// the loft is split there.
///
/// A sharp section ends one piece of the loft and starts the next, so the
/// surface has a crease along it. Without the flag the loft is smooth across the
/// section. A section at either end of the row cannot be sharp: there is nothing
/// to split. A point is allowed only at an end too.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftSection {
    shape: Shape,
    sharp: bool,
}

/// What a section is made of.
#[derive(Debug, Clone, PartialEq)]
enum Shape {
    /// One curve per segment.
    Curves(Vec<NurbsCurve>),
    /// One point.
    Point(Point3),
}

impl LoftSection {
    /// A section of curves, one per segment, end to start. Not sharp.
    pub fn curves(segments: Vec<NurbsCurve>) -> Self {
        Self {
            shape: Shape::Curves(segments),
            sharp: false,
        }
    }

    /// A section that is one point, at the first or last place of a loft: the
    /// surface closes to it, as a cone does to its apex. Not sharp (a point at
    /// an end cannot be). Its row of control points is built from the section
    /// next to it, with the same knots and the same weights and every control
    /// point at `point`; see [`loft_sections`].
    pub fn point(point: Point3) -> Self {
        Self {
            shape: Shape::Point(point),
            sharp: false,
        }
    }

    /// This section, marked sharp: the loft is split here.
    #[must_use]
    pub fn sharp(mut self) -> Self {
        self.sharp = true;
        self
    }

    /// The curves, one per segment. `None` for a point.
    pub fn segments(&self) -> Option<&[NurbsCurve]> {
        match &self.shape {
            Shape::Curves(segments) => Some(segments),
            Shape::Point(_) => None,
        }
    }

    /// Whether the section is marked [`sharp`](Self::sharp).
    pub fn is_sharp(&self) -> bool {
        self.sharp
    }
}

/// A surface through `sections`, given as `[section][segment]`: every section
/// has the same number of segments, and segment `s` of each section is one
/// column of the loft.
///
/// This is [`loft_sections`] with no section sharp, and gives the same loft,
/// bit for bit, which is one piece; see it for how the surface is fitted and for the errors.
pub fn loft(
    sections: &[Vec<NurbsCurve>],
    options: LoftOptions,
    tolerance: Tolerance,
) -> Result<Loft, ConstructError> {
    let sections: Vec<LoftSection> = sections
        .iter()
        .map(|segments| LoftSection::curves(segments.clone()))
        .collect();
    loft_sections(&sections, options, tolerance)
}

/// A [`Loft`] through `sections`, with one [`LoftPiece`] for each piece between
/// sharp sections, in order, and one piece when no section is sharp.
///
/// Sharp sections at inner indices `k1 < k2 < ...` of `n` sections split the row
/// into the pieces `[0, k1]`, `[k1, k2]`, ..., `[km, n - 1]`. A sharp section is
/// the last section of one piece and the first of the next, and there the two
/// surfaces share a boundary curve: the last row of control points of one is the
/// first row of the other, with equal points and weights bit for bit and the
/// same `u` knots.
///
/// The curves of each segment, over every curve section of every piece, are
/// made compatible together with [`make_compatible`] (once per segment). A piece
/// therefore carries knots from sections it does not pass through, but the
/// shared section is one curve. Then each piece is fitted on its own: a
/// piece of `m` sections has the default degree `min(3, m - 1)`, and its
/// sections' `v` come from the distances between its own neighbouring sections
/// (the largest distance between corresponding control points over all
/// segments), so its `parameters` run from exactly 0.0 to exactly 1.0 whatever
/// the other pieces are. Every column of control points is interpolated through
/// the sections in weighted coordinates `(w x, w y, w z, w)` (*The NURBS Book*,
/// section 9.2), so a circle is met as a circle even when the sections' weights
/// differ. Each [`LoftPiece::sections`] holds the piece's own sections, `[section]
/// [segment]`, with the shared one in both neighbours.
///
/// A section of several segments must be joined: each segment starts within the
/// linear tolerance of where the one before it ends, and the start is moved onto
/// that end exactly. Either every curve section is closed (its last segment ends
/// within the tolerance of its first segment's start, and is moved onto it) or
/// none is.
///
/// # Points
///
/// The first or the last section may be a [`LoftSection::point`]. It takes no
/// part in making the curves compatible or in the joint and closure checks.
/// After those, its row of each segment is built from the curve section next to
/// it (section 1 for a first point, `n - 2` for a last one): the same knots, the
/// same weights bit for bit, and every control point equal to the point. Its
/// [`CompatibleCurve`] has `map.from == map.to`, the segment's common domain,
/// and `bound` and `knot_shift` of 0.0. The row counts in the distances like any
/// other, so a loft of a circle and a point has degree 1 and is the cone through
/// the circle with the point as its apex. [`LoftPiece::collapsed`] says which sides
/// are points. A point section that is a curve in disguise (a curve whose
/// control points are all within tolerance of one point) is not detected.
///
/// # Errors
///
/// Fails, in this order, with: fewer than two sections (`TooFewSections`); a
/// sharp section at either end (`SharpEndSection`, the first one's index, then
/// the last one's; a point at an end marked sharp is this error too); a point
/// that is not first or last (`InnerPointSection`, the lowest index, sharp or
/// not); no curve section, or no segments in the first one (`NoSegments`); a
/// curve section with a different segment count from the first one
/// (`SegmentCountMismatch`, its index in `sections`); a degree out of range for
/// a piece, piece by piece (`InvalidDegree`, `sections` is that piece's count,
/// points included); [`make_compatible`]'s errors, segment by segment (their
/// `index` is the position among the curve sections, which is one less than the
/// index in `sections` after a first point); a joint that is not joined
/// (`SectionNotJoined`); open and closed curve sections mixed (`MixedClosure`;
/// both indices are in `sections`); two neighbouring sections closer than the
/// linear tolerance (`SectionsTooClose`: `distance < linear` is refused, equal
/// is accepted; the index is in `sections`; for a point, the distance is that of
/// the farthest control point of its neighbour); the parameters or knots not
/// computed (`Fit`); then, piece by piece and segment by segment, the
/// interpolation not solved (`Fit`), a weight that is not positive and finite
/// (the error names the segment, not the piece), or a surface refused.
pub fn loft_sections(
    sections: &[LoftSection],
    options: LoftOptions,
    tolerance: Tolerance,
) -> Result<Loft, ConstructError> {
    fit_loft(sections, &LoftEnds::default(), options, tolerance, None)
}

/// A one-piece loft through `sections` with the sections' `v` given: `parameters`
/// has one value per section, from exactly 0.0 to exactly 1.0, strictly
/// increasing. Everything else is [`loft`]'s, with the default degree.
pub(crate) fn loft_at(
    sections: &[Vec<NurbsCurve>],
    parameters: &[f64],
    tolerance: Tolerance,
) -> Result<Loft, ConstructError> {
    let sections: Vec<LoftSection> = sections
        .iter()
        .map(|segments| LoftSection::curves(segments.clone()))
        .collect();
    fit_loft(
        &sections,
        &LoftEnds::default(),
        LoftOptions::default(),
        tolerance,
        Some(parameters),
    )
}

/// The fit behind [`loft_sections`] and [`loft_with_ends`](crate::loft_with_ends):
/// with `ends` free it is `loft_sections`, bit for bit. `given` are the `v` of
/// the sections of a loft of one piece, in place of the ones computed from the
/// distances.
///
/// The checks of the end derivatives sit after the segment counts (their
/// shapes and values), before the degrees (which they change), and after the
/// joints and closure (their joints).
pub(crate) fn fit_loft(
    sections: &[LoftSection],
    ends: &LoftEnds,
    options: LoftOptions,
    tolerance: Tolerance,
    given: Option<&[f64]>,
) -> Result<Loft, ConstructError> {
    let n = sections.len();
    if n < 2 {
        return Err(ConstructError::TooFewSections { count: n });
    }
    if sections[0].sharp {
        return Err(ConstructError::SharpEndSection { section: 0 });
    }
    if sections[n - 1].sharp {
        return Err(ConstructError::SharpEndSection { section: n - 1 });
    }
    if let Some(section) = (1..n - 1).find(|&k| matches!(sections[k].shape, Shape::Point(_))) {
        return Err(ConstructError::InnerPointSection { section });
    }
    // The curve sections: their index in `sections`, and their curves.
    let mut curve_sections = Vec::with_capacity(n);
    let mut columns: Vec<&[NurbsCurve]> = Vec::with_capacity(n);
    for (k, section) in sections.iter().enumerate() {
        if let Some(segments) = section.segments() {
            curve_sections.push(k);
            columns.push(segments);
        }
    }
    let Some(first_curves) = columns.first() else {
        return Err(ConstructError::NoSegments);
    };
    let segments = first_curves.len();
    if segments == 0 {
        return Err(ConstructError::NoSegments);
    }
    if let Some(at) = columns.iter().position(|s| s.len() != segments) {
        return Err(ConstructError::SegmentCountMismatch {
            section: curve_sections[at],
            expected: segments,
            found: columns[at].len(),
        });
    }

    let end_curves = [sections[0].segments(), sections[n - 1].segments()];
    let (s, e) = loft_ends::check_vectors(end_curves, ends, tolerance)?;

    // The pieces as `(first, last)` section indices, both inclusive.
    let mut ranges = Vec::new();
    let mut first = 0;
    for (k, section) in sections.iter().enumerate().take(n - 1).skip(1) {
        if section.sharp {
            ranges.push((first, k));
            first = k;
        }
    }
    ranges.push((first, n - 1));
    // The derivatives at an end count as conditions of the piece it touches:
    // `(at the start, at the end)` of each piece.
    let counts: Vec<(usize, usize)> = (0..ranges.len())
        .map(|piece| {
            (
                if piece == 0 { s } else { 0 },
                if piece == ranges.len() - 1 { e } else { 0 },
            )
        })
        .collect();
    let mut degrees = Vec::with_capacity(ranges.len());
    for (&(first, last), &(at_start, at_end)) in ranges.iter().zip(&counts) {
        let m = last - first + 1;
        let conditions = m + at_start + at_end;
        let degree = options.degree.unwrap_or_else(|| 3.min(conditions - 1));
        if degree == 0 || degree > conditions - 1 || degree > MAX_DEGREE {
            return Err(ConstructError::InvalidDegree {
                degree,
                sections: m,
            });
        }
        loft_ends::check_derivative_counts(at_start, at_end, degree)?;
        degrees.push(degree);
    }

    // `made[s][c]`: segment `s` of curve section `c`.
    let mut made = Vec::with_capacity(segments);
    for s in 0..segments {
        let column: Vec<NurbsCurve> = columns.iter().map(|section| section[s].clone()).collect();
        made.push(make_compatible(&column, tolerance)?);
    }
    join_segments(&mut made, &curve_sections, tolerance)?;
    loft_ends::check_vectors_joined(&made, ends, tolerance)?;
    let closed = loft_ends::is_closed(&made, tolerance);

    // `compatible[s][k]`: segment `s` of section `k`. A point is first or last,
    // so its neighbour is the first or the last curve section.
    let mut compatible = Vec::with_capacity(segments);
    for column in made {
        let (Some(first_curve), Some(last_curve)) = (column.first(), column.last()) else {
            return Err(ConstructError::NoSegments);
        };
        let first_row = match &sections[0].shape {
            Shape::Point(point) => Some(point_row(first_curve, *point)?),
            Shape::Curves(_) => None,
        };
        let last_row = match &sections[n - 1].shape {
            Shape::Point(point) => Some(point_row(last_curve, *point)?),
            Shape::Curves(_) => None,
        };
        compatible.push(
            first_row
                .into_iter()
                .chain(column)
                .chain(last_row)
                .collect::<Vec<_>>(),
        );
    }

    let distances = section_distances(&compatible);
    if let Some((first, &distance)) = distances
        .iter()
        .enumerate()
        .find(|&(_, &d)| d < tolerance.linear())
    {
        return Err(ConstructError::SectionsTooClose { first, distance });
    }

    let end_rows = loft_ends::end_rows(&compatible, end_curves, ends, n, closed)?;
    let pieces = ranges
        .iter()
        .zip(&degrees)
        .enumerate()
        .map(|(piece, (&(first, last), &degree))| {
            let collapsed = CollapsedSides {
                v_start: matches!(sections[first].shape, Shape::Point(_)),
                v_end: matches!(sections[last].shape, Shape::Point(_)),
            };
            let parameters = match given {
                Some(given) => given.to_vec(),
                None => options
                    .parameterization
                    .parameters_from_distances(&distances[first..last])?,
            };
            fit_piece(
                &compatible,
                first..=last,
                parameters,
                degree,
                collapsed,
                &end_rows.for_piece(piece == 0, piece == ranges.len() - 1),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Loft { pieces })
}

/// The piece through sections `rows` of `compatible` (`[segment][section]`), with
/// the sections' `parameters` across `v`.
fn fit_piece(
    compatible: &[Vec<CompatibleCurve>],
    rows: RangeInclusive<usize>,
    parameters: Vec<f64>,
    degree: usize,
    collapsed: CollapsedSides,
    end_rows: &EndRows,
) -> Result<LoftPiece, ConstructError> {
    let m = parameters.len();
    let (at_start, at_end) = end_rows.counts();
    let conditions = m + at_start + at_end;
    let v_knots = interpolation_knots(degree, &parameters, at_start, at_end)?;

    let mut surfaces = Vec::with_capacity(compatible.len());
    for (segment, column) in compatible.iter().enumerate() {
        let curves = &column[rows.clone()];
        let count = curves[0].curve.control_points().len();
        let mut points = Vec::with_capacity(count * conditions);
        let mut weights = Vec::with_capacity(count * conditions);
        for i in 0..count {
            let section_rows: Vec<[f64; 4]> = curves
                .iter()
                .map(|c| {
                    let (p, w) = (c.curve.control_points()[i], c.curve.weights()[i]);
                    [w * p.x, w * p.y, w * p.z, w]
                })
                .collect();
            let (from_start, from_end) = end_rows.columns(segment, i);
            let fitted = interpolate_control_points::<4>(
                &v_knots,
                &parameters,
                &section_rows,
                &from_start,
                &from_end,
            )?;
            for (j, row) in fitted.iter().enumerate() {
                // The ends are the sections' own points and weights, not
                // `(w x) / w`, which need not give `x` back.
                let end = if j == 0 {
                    Some(&curves[0].curve)
                } else if j == conditions - 1 {
                    Some(&curves[m - 1].curve)
                } else {
                    None
                };
                match end {
                    Some(curve) => {
                        points.push(curve.control_points()[i]);
                        weights.push(curve.weights()[i]);
                    }
                    None => {
                        let w = row[3];
                        points.push(Point3::new(row[0] / w, row[1] / w, row[2] / w));
                        weights.push(w);
                    }
                }
            }
        }
        check_weights(segment, &weights)?;
        let u_knots = curves[0].curve.knots().clone();
        surfaces.push(NurbsSurface::new(
            u_knots,
            v_knots.clone(),
            points,
            weights,
        )?);
    }

    let by_section: Vec<Vec<CompatibleCurve>> = rows
        .map(|k| compatible.iter().map(|column| column[k].clone()).collect())
        .collect();
    Ok(LoftPiece {
        surfaces,
        parameters,
        sections: by_section,
        collapsed,
    })
}

/// The row of a point section next to `neighbour`: its knots, its weights bit
/// for bit, and every control point at `point`. Its map is the identity on the
/// common domain, and it moved nothing.
fn point_row(
    neighbour: &CompatibleCurve,
    point: Point3,
) -> Result<CompatibleCurve, ConstructError> {
    let count = neighbour.curve.control_points().len();
    let curve = NurbsCurve::new(
        neighbour.curve.knots().clone(),
        vec![point; count],
        neighbour.curve.weights().to_vec(),
    )?;
    let common = neighbour.map.to;
    Ok(CompatibleCurve {
        curve,
        map: DomainMap {
            from: common,
            to: common,
        },
        bound: 0.0,
        knot_shift: 0.0,
    })
}

/// The distance between two points, as `fit` measures it.
fn gap(a: Point3, b: Point3) -> f64 {
    (b.x - a.x).hypot(b.y - a.y).hypot(b.z - a.z)
}

/// Check the joints between the segments of each section and snap them.
///
/// In each section, the end of segment `s` and the start of segment `s + 1`
/// must be closer than the linear tolerance; the first section, then the
/// first joint, that is not is `SectionNotJoined`. With two or more segments a
/// section is closed when the end of its last segment is closer than the
/// tolerance to the start of its first; an open section beside a closed one is
/// `MixedClosure`, naming the lowest of each. Then each joint is made exact:
/// segment `s + 1` starts at segment `s`'s last control point, bit for bit,
/// and in a closed section the last segment ends at the first one's start.
/// (Both weights are exactly 1 after `make_compatible`.)
///
/// `compatible` is indexed `[segment][curve section]`, and `sections[c]` is the
/// index of curve section `c` among all sections, which the errors name.
fn join_segments(
    compatible: &mut [Vec<CompatibleCurve>],
    sections: &[usize],
    tolerance: Tolerance,
) -> Result<(), ConstructError> {
    let segments = compatible.len();
    if segments < 2 {
        return Ok(());
    }
    let n = compatible[0].len();
    let linear = tolerance.linear();
    let start = |c: &CompatibleCurve| c.curve.control_points()[0];
    let end = |c: &CompatibleCurve| c.curve.control_points()[c.curve.control_points().len() - 1];

    for section in 0..n {
        for joint in 0..segments - 1 {
            let gap = gap(
                end(&compatible[joint][section]),
                start(&compatible[joint + 1][section]),
            );
            if gap >= linear {
                return Err(ConstructError::SectionNotJoined {
                    section: sections[section],
                    joint,
                    gap,
                });
            }
        }
    }
    let closed: Vec<bool> = (0..n)
        .map(|section| {
            gap(
                end(&compatible[segments - 1][section]),
                start(&compatible[0][section]),
            ) < linear
        })
        .collect();
    if let (Some(open), Some(closed)) = (
        closed.iter().position(|&c| !c),
        closed.iter().position(|&c| c),
    ) {
        return Err(ConstructError::MixedClosure {
            open: sections[open],
            closed: sections[closed],
        });
    }

    for (section, &is_closed) in closed.iter().enumerate() {
        for joint in 0..segments - 1 {
            let point = end(&compatible[joint][section]);
            move_point(&mut compatible[joint + 1][section], 0, point)?;
        }
        if is_closed {
            let point = start(&compatible[0][section]);
            let last = &mut compatible[segments - 1][section];
            let index = last.curve.control_points().len() - 1;
            move_point(last, index, point)?;
        }
    }
    Ok(())
}

/// `curve` with control point `index` replaced by `point`.
fn move_point(
    curve: &mut CompatibleCurve,
    index: usize,
    point: Point3,
) -> Result<(), ConstructError> {
    let mut points = curve.curve.control_points().to_vec();
    points[index] = point;
    curve.curve = NurbsCurve::new(
        curve.curve.knots().clone(),
        points,
        curve.curve.weights().to_vec(),
    )?;
    Ok(())
}

/// The distance from each section to the next: the largest distance between
/// corresponding control points over every segment.
fn section_distances(compatible: &[Vec<CompatibleCurve>]) -> Vec<f64> {
    let n = compatible[0].len();
    (0..n - 1)
        .map(|k| {
            let mut largest = 0.0_f64;
            for curves in compatible {
                let a = curves[k].curve.control_points();
                let b = curves[k + 1].curve.control_points();
                for (p, q) in a.iter().zip(b) {
                    let d = (q.x - p.x).hypot(q.y - p.y).hypot(q.z - p.z);
                    if d > largest {
                        largest = d;
                    }
                }
            }
            largest
        })
        .collect()
}

/// The first weight, in net order `i * n_v + j`, that is not greater than zero
/// or not finite (`0.0`, `-0.0`, NaN and infinities all fail).
fn check_weights(segment: usize, weights: &[f64]) -> Result<(), ConstructError> {
    match weights
        .iter()
        .enumerate()
        .find(|&(_, &w)| !(w > 0.0 && w.is_finite()))
    {
        Some((index, &weight)) => Err(ConstructError::NonPositiveWeight {
            segment,
            index,
            weight,
        }),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::check_weights;
    use crate::ConstructError;

    /// The refusal, as (segment, index, weight bits).
    fn refused(segment: usize, weights: &[f64]) -> Option<(usize, usize, u64)> {
        match check_weights(segment, weights) {
            Ok(()) => None,
            Err(ConstructError::NonPositiveWeight {
                segment,
                index,
                weight,
            }) => Some((segment, index, weight.to_bits())),
            Err(other) => panic!("not a weight error: {other:?}"),
        }
    }

    #[test]
    fn no_weights_and_positive_weights_pass() {
        assert_eq!(check_weights(0, &[]), Ok(()));
        assert_eq!(check_weights(0, &[1.0]), Ok(()));
        assert_eq!(check_weights(3, &[1.0, 0.5, 2.0, 1e300]), Ok(()));
    }

    #[test]
    fn positive_zero_is_refused() {
        // The test is `weight > 0.0`: 0.0 is not greater.
        assert_eq!(refused(0, &[0.0]), Some((0, 0, 0.0f64.to_bits())));
    }

    #[test]
    fn negative_zero_is_refused() {
        assert_eq!(refused(0, &[-0.0]), Some((0, 0, (-0.0f64).to_bits())));
    }

    #[test]
    fn nan_is_refused() {
        // `NaN > 0.0` is false, so the negated test catches it; the weight is
        // returned as it was (a NaN, compared by bits).
        let r = refused(0, &[f64::NAN]).unwrap();
        assert_eq!((r.0, r.1), (0, 0));
        assert!(f64::from_bits(r.2).is_nan());
    }

    #[test]
    fn positive_infinity_is_refused() {
        // Greater than 0.0, but not finite.
        assert_eq!(
            refused(0, &[f64::INFINITY]),
            Some((0, 0, f64::INFINITY.to_bits()))
        );
    }

    #[test]
    fn negative_infinity_is_refused() {
        assert_eq!(
            refused(0, &[f64::NEG_INFINITY]),
            Some((0, 0, f64::NEG_INFINITY.to_bits()))
        );
    }

    #[test]
    fn negative_weights_are_refused_including_the_smallest() {
        assert_eq!(refused(0, &[-1.0]), Some((0, 0, (-1.0f64).to_bits())));
        assert_eq!(refused(0, &[-5e-324]), Some((0, 0, (-5e-324f64).to_bits())));
    }

    #[test]
    fn the_smallest_normal_weight_is_accepted() {
        // `f64::MIN_POSITIVE` is greater than 0.0 and finite.
        assert_eq!(check_weights(0, &[f64::MIN_POSITIVE]), Ok(()));
    }

    #[test]
    fn the_smallest_subnormal_weight_is_accepted() {
        // 5e-324 > 0.0: the boundary is zero, not the smallest normal number.
        assert_eq!(check_weights(0, &[5e-324]), Ok(()));
        assert_eq!(check_weights(0, &[1.0, 5e-324, 1.0]), Ok(()));
    }

    #[test]
    fn the_largest_finite_weight_is_accepted() {
        assert_eq!(check_weights(0, &[f64::MAX]), Ok(()));
    }

    #[test]
    fn the_first_bad_index_is_reported() {
        assert_eq!(
            refused(0, &[1.0, 2.0, 0.0, f64::NAN, -1.0]),
            Some((0, 2, 0.0f64.to_bits()))
        );
        let r = refused(0, &[f64::NAN, 0.0]).unwrap();
        assert_eq!(r.1, 0);
        assert_eq!(
            refused(0, &[1.0, f64::INFINITY, 0.0]),
            Some((0, 1, f64::INFINITY.to_bits()))
        );
        // The last index, after good ones.
        assert_eq!(
            refused(0, &[1.0, 1.0, 1.0, -0.0]),
            Some((0, 3, (-0.0f64).to_bits()))
        );
    }

    #[test]
    fn the_segment_is_passed_through() {
        assert_eq!(refused(7, &[1.0, 0.0]), Some((7, 1, 0.0f64.to_bits())));
        assert_eq!(refused(0, &[0.0]).unwrap().0, 0);
        assert_eq!(refused(usize::MAX, &[0.0]).unwrap().0, usize::MAX);
    }
}
