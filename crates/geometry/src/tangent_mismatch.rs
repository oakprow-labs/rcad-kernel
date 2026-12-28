use crate::boundary::for_each_sample;
use crate::{
    BoundarySide, GeometryError, ParameterRange, SurfaceDerivatives, Vector3, WorstSample,
    normal_is_undefined,
};
use numeric::Tolerance;

/// The outcome of [`tangent_mismatch`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TangentMismatch {
    /// The largest distance between the two surfaces' points at one
    /// parameter, in mm. Every sample counts, skipped ones too, so it is
    /// always there. The first such sample if several tie.
    pub gap: WorstSample,
    /// The largest angle between the two normals, in radians, in `[0, pi]`.
    /// The first such sample if several tie. `None` if no sample had both
    /// normals. `None` is not a match.
    pub angle: Option<WorstSample>,
    /// Samples whose angle was measured.
    pub compared: usize,
    /// Samples left out of the angle because a normal was undefined by
    /// [`normal_is_undefined`], on either side. Their gap still counts.
    pub skipped: usize,
}

/// The largest gap, and the largest angle between normals, between two
/// surfaces along a shared boundary, at sample points.
///
/// A gap of zero with an angle of zero is G1: the surfaces meet and share a
/// tangent plane. The result is a sampled maximum, so it can be too small,
/// and it does not bound the difference between samples.
///
/// # Matching
///
/// The paths share one parameter, as the p-curves of an edge do: the points
/// compared are `S_a(p_a(t))` and `S_b(p_b(t))` for the same `t`. Both path
/// domains must contain `range`; they need not be equal. The gap is measured,
/// never checked: unlike [`curvature_mismatch`](crate::curvature_mismatch),
/// surfaces that do not meet are not an error, since how far apart they are
/// is the answer. Paths that run opposite ways show as a large gap, not as a
/// believable angle.
///
/// # Samples
///
/// The samples are those of [`curvature_mismatch`](crate::curvature_mismatch)
/// for the same input: `range` is cut where either path has a break and where
/// either path crosses a break of its surface, and each piece gets
/// `samples_per_piece` evenly spaced samples, both ends included, taken from
/// inside the piece. A cut is therefore sampled twice. Below 2 counts as 2.
/// Going from `n` to `2n - 1` keeps every sample, so neither number can get
/// smaller. The limits on cuts are those of `curvature_mismatch`. Few samples
/// can miss a peak, and on a closed boundary can miss that the paths run
/// opposite ways; 16 or more is sensible.
///
/// For every input, `compared + skipped` is the number of pieces times
/// `samples_per_piece` (at least 2).
///
/// # Normals
///
/// A normal is `S_u x S_v`, made a unit vector. It is undefined, and the
/// sample is counted in `skipped` and left out of the angle, if a first
/// partial is missing or [`normal_is_undefined`] says so (`<=` is undefined).
/// The gap of such a sample still counts, so two cone halves that miss at the
/// apex show the miss. A cross product whose length overflows is undefined.
/// The path's direction is not used, so a path with no direction is compared,
/// not skipped.
///
/// The surface used on the same side of its path as the other has its normal
/// reversed, so that a surface and its inside-out copy measure the same, and
/// a surface folded back on itself gives pi, not 0.
///
/// The angle is the `atan2` of the cross and dot products of the unit
/// normals, so it is accurate to about `2e-16` radian near 0 and near pi.
///
/// # Other points
///
/// - The same surface may be used twice: with two paths for a seam, or with
///   one path and both sides for a line inside a surface.
/// - Swapping `a` and `b` gives an equal result.
/// - `tolerance` is used only by the normal rule.
///
/// # Errors
///
/// The first failure wins:
///
/// 1. [`GeometryError::ParameterOutOfDomain`] for `range.start()` against
///    `a`'s path then `b`'s, then `range.end()` likewise.
/// 2. Errors from evaluating the paths while cutting.
/// 3. Per sample, in ascending `t`: errors of the path and
///    [`Surface::derivatives_from`](crate::Surface::derivatives_from) for
///    `a`, then `b` (a path that leaves its surface's domain gives
///    `ParameterOutOfDomain`); then [`GeometryError::Overflow`] if the gap is
///    not finite.
///
/// Nothing fails after the normal rule.
///
/// # Example
///
/// A plane tangent to a cylinder along a line of it, then turned about that
/// line by a known angle. The line is on the axis of the turn, so the gap
/// stays 0 and the angle is the turn.
///
/// ```
/// use rcad_geometry::{
///     BoundarySide, Cylinder, Frame, Line2, NormalScale, ParameterRange, PathSide, Plane,
///     Point2, Point3, Vector2, Vector3, tangent_mismatch,
/// };
/// use numeric::Tolerance;
///
/// let tol = Tolerance::default();
/// let r = 2.0;
/// let turn: f64 = 0.3;
/// let range = |a, b| ParameterRange::new(a, b).unwrap();
/// let frame = Frame::new(
///     Point3::new(0.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0), tol,
/// ).unwrap();
/// let cylinder = Cylinder::new(frame, r, range(-1.0, 1.0), range(0.0, 1.0), tol).unwrap();
/// // The line `u = 0` of the cylinder, `(r, 0, v)`. A plane through it, with
/// // its `u` axis up, and its normal turned from outwards by `turn` about it.
/// let tilted = Frame::new(
///     Point3::new(r, 0.0, 0.0),
///     Vector3::new(turn.cos(), turn.sin(), 0.0),
///     Vector3::new(0.0, 0.0, 1.0),
///     tol,
/// ).unwrap();
/// let plane = Plane::new(tilted, range(0.0, 1.0), range(-1.0, 1.0), tol).unwrap();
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
/// let found = tangent_mismatch(&a, &b, range(0.0, 1.0), 16, tol).unwrap();
/// assert!(found.gap.value < 1e-12);
/// assert!((found.angle.unwrap().value - turn).abs() < 1e-12);
/// assert_eq!((found.compared, found.skipped), (16, 0));
/// ```
pub fn tangent_mismatch(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    samples_per_piece: usize,
    tolerance: Tolerance,
) -> Result<TangentMismatch, GeometryError> {
    let mut gap: Option<WorstSample> = None;
    let mut angle: Option<WorstSample> = None;
    let mut compared = 0;
    let mut skipped = 0;
    for_each_sample(a, b, range, samples_per_piece, 1, |sample| {
        let distance = (sample.a.point() - sample.b.point()).length();
        if !distance.is_finite() {
            return Err(GeometryError::Overflow);
        }
        if gap.is_none_or(|worst| distance > worst.value) {
            gap = Some(WorstSample {
                value: distance,
                parameter: sample.t,
            });
        }
        let (Some(na), Some(nb)) = (
            unit_normal(a, &sample.a, tolerance),
            unit_normal(b, &sample.b, tolerance),
        ) else {
            skipped += 1;
            return Ok(());
        };
        // Crossing the boundary leaves `b` against its own inward direction,
        // so the normals agree when the surfaces are on opposite sides of
        // their paths, and are opposite when both are on the same side.
        let nb = if a.interior == b.interior {
            nb * -1.0
        } else {
            nb
        };
        let between = na.cross(nb).length().atan2(na.dot(nb));
        compared += 1;
        if angle.is_none_or(|worst| between > worst.value) {
            angle = Some(WorstSample {
                value: between,
                parameter: sample.t,
            });
        }
        Ok(())
    })?;
    // The sampler gives at least two samples for any range that passed the
    // domain checks, so `gap` is set; an empty sampler is reported as an
    // overflow rather than invented.
    let gap = gap.ok_or(GeometryError::Overflow)?;
    Ok(TangentMismatch {
        gap,
        angle,
        compared,
        skipped,
    })
}

/// The unit normal of a side at a sample, or `None` where it is undefined: a
/// first partial is missing, the cross product is too small by
/// [`normal_is_undefined`] or not finite, or it cannot be made a unit vector.
fn unit_normal(
    side: &BoundarySide,
    derivatives: &SurfaceDerivatives,
    tolerance: Tolerance,
) -> Option<Vector3> {
    let (su, sv) = (derivatives.get(1, 0)?, derivatives.get(0, 1)?);
    let cross = su.cross(sv);
    if normal_is_undefined(cross.length(), &side.scale, tolerance.linear()) {
        return None;
    }
    cross.normalized().ok()
}
