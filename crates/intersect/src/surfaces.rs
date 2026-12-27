//! What intersecting two surfaces computes: which pair it is, and the curves
//! and points of the pieces that the pair's own module finds.

mod arcs;
mod clip;
mod cylinder_branches;
mod cylinder_cylinder;
mod plane_cylinder;
mod plane_plane;

use crate::curve_surface::shift_into;
use crate::pcurve::{Pcurve, PcurveError, intersection_pcurve};
use crate::{
    Contact, CurveParameter, Facing, IntersectError, IntersectionCurve, IntersectionPoint,
    SurfaceIntersection,
};
use cylinder_branches::{BETWEEN, Branch};
use geometry::{Curve, Cylinder, Line, ParameterRange, Plane, Point2, Point3, Surface, Vector3};
use numeric::Tolerance;
use plane_cylinder::Conic;
use std::f64::consts::TAU;
use std::sync::Arc;

/// Where `first` meets `second`, as a tolerant intersection of the patches
/// their domains cover.
///
/// Solved in closed form for two [`Plane`]s, for a [`Plane`] with a
/// [`Cylinder`], and for two cylinders that are one surface, whose axes are
/// parallel, or whose radii are equal and whose axes meet. The curves of any
/// other two cylinders are fitted, and those that touch, or nearly do, are
/// [`IntersectError::SingularIntersection`].
///
/// `tol` is the linear tolerance. Every rule is a distance:
///
/// - Two planes are [`Coincident`](SurfaceIntersection::Coincident) if every
///   point of either patch is less than `tol` (`<`) from the other's carrier.
///   The deviation is the largest such distance over the first patch if that
///   is less than `tol`, and over the second patch if not. Otherwise they
///   meet in the line where the carriers cross, or in nothing if the carriers
///   are parallel.
/// - A plane lies along a cylinder's axis if a point that moves along the
///   axis by the height of the cylinder changes its distance from the plane
///   by less than `tol` (`<`), the height is `tol` or more, and the plane is
///   less than 45 degrees from the axis. Its
///   gap is then judged halfway up: with `q` the distance from the axis, in
///   the cross-section, to the plane, and `r` the radius, they miss if
///   `q - r >= tol`, touch along one [`Tangent`](Contact::Tangent) line if
///   `|q - r| < tol`, and cross in two lines if `q - r <= -tol`. The touching
///   line is halfway between the plane and the cylinder.
///
///   A plane that touches may still cut, by less than `tol`, in two lines
///   `h` to each side of the touching line, up to about `sqrt(2 r tol)`.
///   A cut no deeper than the distances round by (`<=`), `64 eps * size`
///   with `size` how far the patches reach from the origin of space, is no
///   cut, however the patches are turned: the touching line is the result,
///   and `Empty` if the touching line is outside a patch, even where a line
///   of the cut is inside both.
///   A deeper cut has its lines, and the touching line stands for them. If
///   `h >= tol` and one of them is inside both patches `tol` or more beyond
///   where the touching line is, or where the touching line is not inside at
///   all, the lines of the cut that are inside are the result instead, as
///   [`Transversal`](Contact::Transversal) lines.
/// - A plane that does not lie along the axis crosses it, and meets the
///   carrier in one circle or ellipse. With `a` the angle between its normal
///   and the axis and `r` the radius, it is square to the axis if its distance
///   changes by less than `tol` over the diameter, `2 r sin a < tol` (`<`).
///   The result is then the circle of radius `r` at the height where the plane
///   crosses the axis. The cut reaches `r tan a` above and below that height:
///   if it reaches the cylinder's heights (`<=`, up to rounding) the circle is
///   held inside them, and if not the result is `Empty`. Every other plane
///   gives the ellipse with radii `r / cos a` and `r`.
///
///   The circle or ellipse is cut to the parts inside both patches: arcs,
///   closed if their ends are less than `tol` apart (`<`), and
///   [isolated points](crate::PointKind::Isolated) where a part is shorter
///   than `tol` (`<`), an elliptic arc's length measured from below as
///   [`Ellipse::new`](geometry::Ellipse::new) measures it.
///
///   An arc ends at the end of a patch itself. Rounding changes only this, with
///   `w` the allowance `64 eps * size / cos a`, at most `tol`, and `r sin^2 a`
///   more for the circle that stands for a tilted cut, still at most `tol`. A
///   conic that goes past an end by no more than `w`, or `tol / 2` if that is
///   less, is not cut there. One that stops short of a patch by no more than
///   `w`, or comes no more than `16 eps * size` into it, `r sin^2 a` more for
///   the circle, touches it in a point, the farthest it goes. And where two
///   cuts are less than `tol` apart, as at a corner, the conic may be outside
///   and still count as inside: by a quarter of what it may go past an end
///   uncut, or by what it may come into a patch and only touch it, whichever
///   is more. So a conic is inside a patch to within `tol`.
/// - Two cylinders are [`Coincident`](SurfaceIntersection::Coincident) if
///   every point of either patch is less than `tol` (`<`) from the other's
///   carrier, with the deviation taken as for planes. The facing is that of
///   the normals, which point away from the axes, at the middle of the patch
///   that gives the deviation: [`Same`](Facing::Same) along one axis, and
///   [`Opposite`](Facing::Opposite) for a patch along the outside of the
///   other cylinder.
/// - Otherwise their axes are parallel if they are less than 45 degrees apart
///   and `s (h + s d) < tol` (`<`), with `s` the sine of the angle between
///   them, `h` the height of the shorter patch and `d` the larger diameter.
///   With `g` the distance between the two circles of the cross-section,
///   halfway along where both patches reach, they miss if `g >= tol`, touch
///   along one [`Tangent`](Contact::Tangent) line halfway between them if
///   `|g| < tol`, and cross in two lines if `g <= -tol`. Surfaces that touch
///   may still cut, and then the rules of a plane along the axis say when the
///   lines of the cut are the result.
///
///   Radii that differ by less than `tol` (`<`) are one radius here. Circles
///   of one radius that are not outside each other are nearest where they
///   cross, and neither side of the offset between them is the nearer one. So
///   where they cut by less than `tol`, and by more than the distances round
///   by, the lines of the cut that are inside both patches are the result. If
///   neither is, there is a `Tangent` line on each side of the offset where
///   that line is inside both and the surfaces are less than `tol` (`<`)
///   apart. Towards the axis of the larger radius they are the distance of
///   the axes and the difference of the radii apart, which has to be less
///   than `tol`; on the other side they always are that near. A very shallow
///   cut of a thin pair is the exception: where both of its lines are less
///   than `tol` (`<`) from the `Tangent` line on the side away from the axis
///   of the larger radius, that line is the result, if it is inside both
///   patches.
///
///   For other radii the lines that a touching line stands for can be much
///   further from it than for a plane. For radii `r` and `s`, one circle
///   inside the other, they are up to about `sqrt(2 r s tol / |r - s|)` to
///   each side of it, and at most about the smaller radius: 141 mm for radii
///   of 10000 and 9999.9 mm at the default tolerance, where one touching line
///   is still the result.
/// - Otherwise, if the radii differ by less than `tol` (`<`) and the axes,
///   taken as lines, pass less than `tol` (`<`) from each other, they meet in
///   two ellipses in the two planes that halve the angle between the axes,
///   with the mean of the radii, centred halfway between the axes where they
///   are nearest. The ellipses cross at two points, each a
///   [crossing](crate::PointKind::Crossing) if two curves of the result go
///   through it. They are cut to the patches as the ellipse of a plane is.
/// - Every other pair, with `r <= s` the radii and `h` the distance of the
///   axes, taken as lines: they miss if `h - r - s >= d`, where `d` is `tol`,
///   or `64 eps * size` over the sine of the angle between the axes if that is
///   more, which is what `h` may round by. If `h + r - s <= -d`, so that every
///   ruling of the thinner reaches `d` or more into the wider, they meet in two
///   [`Transversal`](Contact::Transversal) curves, one where the rulings of
///   the thinner enter the wider and one where they leave it, whose parameter is
///   the angle on the thinner cylinder. If `h + r - s >= d` and
///   `h - r - s <= -d`, only some rulings do, and they meet in one such curve,
///   which turns back at the first and the last of them. Its angle on the thinner
///   is `middle + half cos t` for the parameter `t`. In between they touch or
///   nearly do, and how many curves there are is not decided.
///
///   Each curve is a cubic [`NurbsCurve`](nurbs::NurbsCurve). Before the
///   p-curves, it is within `tol / 4` of both
///   carriers all the way along, which the Bernstein coefficients of its
///   squared distance from each axis show. It is cut to the patches up to the
///   rounding that an ellipse is, at angles found from the rims and the ends of
///   the turns, and a part shorter than `tol` (`<`) is an
///   [isolated point](crate::PointKind::Isolated). A stretch further than
///   `tol / 2` outside the patches is not added to one that is inside them or
///   nearer, so two rims a little apart are not run together. On its own,
///   within `tol`, it is still reported, as a short curve or as points.
///
///   Where the carriers cross at a flat angle, a point near both can still be
///   far along them from the exact curve. So a fitted curve is also held to
///   `tol / 2` from the exact one (`<=`) halfway between its samples, plus
///   `64 eps * size` over the sine of the angle between the axes. Where that
///   takes more knots or samples than are allowed it is held to `4 tol`, and
///   as a last step to the carriers alone. Of 830 pairs with two curves, with
///   axes 1e-2 radians or more apart and thinner radii of up to 3 m, none was
///   more than `tol` from the exact curve at any point, and with 5 and 10 m it
///   has been `3.3 tol`. Of 160 pairs with one curve 2 were, by up to `3.2 tol`,
///   with thinner radii of 3 and 8 m and almost two curves. With axes closer to
///   parallel it has been `46 tol`:
///   mostly by rounding, as `size` is that of the patches, which are then long,
///   and thin pairs, about 1 mm in radius, can also need `4 tol`.
///
///   These figures are for the default tolerance. At finer ones, down to
///   1e-8 mm, a curve has been `176 tol` from the exact one, held to the
///   carriers alone.
///
/// A line is cut to the part inside both patches, up to rounding, which is
/// allowed to move a line further the smaller the angle between the
/// carriers. A line may start up to `tol` from the edge of a patch it is
/// along, and drift by as much again along it, so a line is inside a patch
/// to within twice `tol` at the most. A part shorter than `tol` (`<`) is an
/// [isolated point](crate::PointKind::Isolated).
///
/// # Errors
///
/// [`IntersectError::UnsupportedSurface`] for a cylinder shorter than `tol`
/// with a plane less than 45 degrees from its axis, for a circle, an ellipse
/// or a fitted curve on a cylinder of radius less than `tol`.
/// [`IntersectError::SingularIntersection`] for two cylinders with neither
/// parallel axes nor ellipses that touch, or are nearer to it than the distance
/// `d` above, from outside or with the thinner against the inside of the wider.
/// The carriers are judged, so it is also returned where they touch outside the
/// patches.
/// [`IntersectError::Geometry`] if a distance, or a product of two such as the
/// square of a radius, is too large for an `f64`.
/// [`IntersectError::ToleranceNotMet`] if a curve or its p-curve cannot be
/// had within `tol`, which takes shapes so large or so far off that `f64`
/// rounds by more than that. So does an ellipse so long, a plane almost along
/// the axis of a tall cylinder or two tall cylinders almost along each other,
/// that `64 eps` times its reach from the origin of space is `tol` or more.
/// A fitted curve cannot be had either where it or its p-curve needs more knots
/// or samples than are allowed. That refuses some wide pairs that barely pass
/// one through the other: it has been seen with a thinner radius from about 5 m
/// and the thinner a few `tol` inside the wider. It also happens where a rim or
/// the end of a turn passes a fitted curve at its highest or lowest point and
/// `64 eps * size` over the sine of the angle between the axes is about `tol`
/// or more, as for pipes hundreds of metres long whose axes are 3e-4 radians
/// apart: the curve can then be past the rim by as much as that. Wide pairs,
/// nearly parallel ones and those with nearly one radius also take seconds,
/// tens of them at times, in a release build.
/// The ellipses of two cylinders are up to about half the sum of the radius
/// difference and the miss from a surface. Once that sum is about `tol`, a rim
/// that cuts one can leave its p-curve half of `tol`, which is then not
/// enough.
pub fn intersect_surfaces(
    first: &dyn Surface,
    second: &dyn Surface,
    tolerance: Tolerance,
) -> Result<SurfaceIntersection, IntersectError> {
    let kinds = (Kind::of(first)?, Kind::of(second)?);
    let mut crossings = Vec::new();
    let pieces = match kinds {
        (Kind::Plane(a), Kind::Plane(b)) => {
            if let Some(deviation) = plane_plane::coincidence(a, b, tolerance)? {
                let same = a.frame().z_axis().dot(b.frame().z_axis()) > 0.0;
                let facing = if same { Facing::Same } else { Facing::Opposite };
                return Ok(SurfaceIntersection::coincident(facing, deviation));
            }
            plane_plane::pieces(a, b, tolerance)?
        }
        (Kind::Plane(plane), Kind::Cylinder(cylinder))
        | (Kind::Cylinder(cylinder), Kind::Plane(plane)) => {
            plane_cylinder::pieces(plane, cylinder, tolerance)?
        }
        (Kind::Cylinder(a), Kind::Cylinder(b)) => {
            if let Some((facing, deviation)) = cylinder_cylinder::coincidence(a, b, tolerance)? {
                return Ok(SurfaceIntersection::coincident(facing, deviation));
            }
            let (pieces, at) = cylinder_cylinder::pieces(a, b, tolerance)?;
            crossings = at;
            pieces
        }
    };
    let mut curves = Vec::new();
    let mut points = Vec::new();
    // The curves through each crossing.
    let mut through = vec![Vec::new(); crossings.len()];
    for piece in pieces {
        match piece.recorded(first, second, tolerance)? {
            Some(curve) => {
                for (&at, on) in crossings.iter().zip(&mut through) {
                    let passes = piece.passes(at, tolerance);
                    on.extend(passes.map(|t| CurveParameter::new(curves.len(), t)));
                }
                curves.push(curve);
            }
            None => {
                let point = piece.path.point(piece.from + (piece.to - piece.from) / 2.0);
                let uv = (kinds.0.parameters(point), kinds.1.parameters(point));
                points.push(IntersectionPoint::isolated(point, uv.0, uv.1));
            }
        }
    }
    for (at, on) in crossings.into_iter().zip(through) {
        // A point on a curve is no point of its own, and two there are one.
        let mut seen = !on.is_empty();
        points.retain(|p: &IntersectionPoint| {
            !tolerance.is_zero((p.point - at).length()) || !std::mem::replace(&mut seen, true)
        });
        if on.len() >= 2 {
            let uv = (kinds.0.parameters(at), kinds.1.parameters(at));
            points.push(IntersectionPoint::crossing(at, uv.0, uv.1, on));
        }
    }
    Ok(SurfaceIntersection::from_parts(curves, points))
}

/// The part of a line or of a conic that is inside both patches: its points
/// from the parameter `from` to `to`. A `to` before `from` is by rounding
/// alone.
struct Piece {
    path: Path,
    from: f64,
    to: f64,
    contact: Contact,
}

#[derive(Clone)]
enum Path {
    /// `origin + direction * t`. A `centred` piece of it becomes a line
    /// whose parameter is 0 halfway along, where its p-curve on a cylinder
    /// takes its angle, so that a line that leans a little to the axis is off
    /// by the least.
    Line {
        origin: Point3,
        direction: Vector3,
        centred: bool,
    },
    Conic(Conic),
    /// A curve of two cylinders with no closed form, fitted over its own
    /// parameter.
    Branch(Arc<Branch>),
}

impl Path {
    fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Line {
                origin, direction, ..
            } => *origin + *direction * t,
            Self::Conic(conic) => conic.point(t),
            Self::Branch(branch) => branch.point(t),
        }
    }
}

impl Piece {
    /// The piece as a curve of the result, `None` if it is shorter than the
    /// tolerance. A fitted curve is held as near to the exact one as it and its
    /// p-curves can be had.
    fn recorded(
        &self,
        first: &dyn Surface,
        second: &dyn Surface,
        tolerance: Tolerance,
    ) -> Result<Option<IntersectionCurve>, IntersectError> {
        let made = |between| {
            let curve = self.curve(between, tolerance)?;
            let on_both = |curve| record(curve, self.contact, first, second, tolerance);
            curve.map(on_both).transpose()
        };
        match self.path {
            Path::Branch(_) => first_met(&BETWEEN, made),
            _ => made(0.0),
        }
    }

    /// The curve of the piece, `None` if it is shorter than the tolerance. A
    /// fitted one keeps the share `between` of it to the exact curve.
    fn curve(
        &self,
        between: f64,
        tolerance: Tolerance,
    ) -> Result<Option<Arc<dyn Curve + Send + Sync>>, IntersectError> {
        let (from, to) = (self.from, self.to);
        match &self.path {
            &Path::Line {
                direction, centred, ..
            } => {
                let length = to - from;
                if tolerance.is_zero(length) || length < 0.0 {
                    return Ok(None);
                }
                let zero = if centred { from + length / 2.0 } else { from };
                let range = ParameterRange::new(from - zero, to - zero)?;
                let line = Line::new(self.path.point(zero), direction, range, tolerance)?;
                Ok(Some(Arc::new(line)))
            }
            Path::Conic(conic) => conic.curve(from, to, tolerance),
            Path::Branch(branch) => {
                let curve = branch.curve(from, to, between, tolerance)?;
                Ok(curve.map(|curve| Arc::new(curve) as _))
            }
        }
    }

    fn centred(mut self) -> Self {
        if let Path::Line { centred, .. } = &mut self.path {
            *centred = true;
        }
        self
    }

    /// The parameter at which a piece of a conic is less than the tolerance
    /// from `point`, at the point's angle or else at the nearer end.
    fn passes(&self, point: Point3, tolerance: Tolerance) -> Option<f64> {
        let Path::Conic(conic) = &self.path else {
            return None;
        };
        let (from, to) = (self.from, self.to);
        let on = from + (conic.parameter(point) - from).rem_euclid(TAU);
        let t = if on <= to {
            on
        } else if on - to < from + TAU - on {
            to
        } else {
            from
        };
        tolerance
            .is_zero((conic.point(t) - point).length())
            .then_some(t)
    }
}

#[derive(Clone, Copy)]
enum Kind<'a> {
    Plane(&'a Plane),
    Cylinder(&'a Cylinder),
}

impl<'a> Kind<'a> {
    fn of(surface: &'a dyn Surface) -> Result<Self, IntersectError> {
        let any = surface.as_any();
        let plane = any.downcast_ref::<Plane>().map(Self::Plane);
        plane
            .or_else(|| any.downcast_ref::<Cylinder>().map(Self::Cylinder))
            .ok_or(IntersectError::UnsupportedSurface)
    }

    /// The parameters, inside the domains, of a point that is on the patch.
    fn parameters(self, point: Point3) -> Point2 {
        let clamp = |x: f64, domain: ParameterRange| x.clamp(domain.start(), domain.end());
        match self {
            Self::Plane(plane) => {
                let f = plane.frame();
                let offset = point - f.origin();
                Point2::new(
                    clamp(offset.dot(f.x_axis()), plane.u_domain()),
                    clamp(offset.dot(f.y_axis()), plane.v_domain()),
                )
            }
            Self::Cylinder(cylinder) => {
                let f = cylinder.frame();
                let offset = point - f.origin();
                let angle = offset.dot(f.y_axis()).atan2(offset.dot(f.x_axis()));
                let domain = cylinder.u_domain();
                let u = shift_into(angle, domain).unwrap_or_else(|| {
                    let (start, end) = (domain.start(), domain.end());
                    if turned_by(angle, start) < turned_by(angle, end) {
                        start
                    } else {
                        end
                    }
                });
                Point2::new(u, clamp(offset.dot(f.z_axis()), cylinder.v_domain()))
            }
        }
    }
}

/// What `made` gives for the first of `shares` that it can meet, or its error for
/// the last. Any other error than `ToleranceNotMet` ends it at once.
fn first_met<T>(
    shares: &[f64],
    made: impl Fn(f64) -> Result<T, IntersectError>,
) -> Result<T, IntersectError> {
    let mut found = Err(IntersectError::ToleranceNotMet {});
    for &share in shares {
        found = made(share);
        if !matches!(found, Err(IntersectError::ToleranceNotMet { .. })) {
            break;
        }
    }
    found
}

/// How far apart two angles are, the shorter way round.
fn turned_by(a: f64, b: f64) -> f64 {
    let turn = (a - b).rem_euclid(TAU);
    turn.min(TAU - turn)
}

fn record(
    curve: Arc<dyn Curve + Send + Sync>,
    contact: Contact,
    first: &dyn Surface,
    second: &dyn Surface,
    tolerance: Tolerance,
) -> Result<IntersectionCurve, IntersectError> {
    let on = |surface| intersection_pcurve(curve.as_ref(), surface, tolerance).map_err(refusal);
    let (a, b): (Pcurve, Pcurve) = (on(first)?, on(second)?);
    let error = a.error.max(b.error);
    let domain = curve.domain();
    let gap = curve.evaluate(domain.end())? - curve.evaluate(domain.start())?;
    let closed = tolerance.is_zero(gap.length());
    let record = IntersectionCurve::new(curve, a.curve, b.curve, error, closed);
    Ok(record.with_contact(contact))
}

fn refusal(error: PcurveError) -> IntersectError {
    match error {
        PcurveError::Geometry(error) => IntersectError::Geometry(error),
        PcurveError::OffSurface { .. } | PcurveError::Fit(_) => IntersectError::ToleranceNotMet {},
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fit::FitError;
    use geometry::GeometryError;

    // Only a fine tolerance has been seen to need the last share.
    #[test]
    fn a_curve_is_loosened_only_as_far_as_it_has_to_be() {
        let not_met = || Err(IntersectError::ToleranceNotMet {});
        // Met from `least` on: the first share that is that much is the one.
        for (least, met) in [(0.0, 0.5), (0.5, 0.5), (3.0, 4.0), (100.0, f64::INFINITY)] {
            let made = |share| if share >= least { Ok(share) } else { not_met() };
            assert_eq!(first_met(&BETWEEN, made), Ok(met));
        }
        assert_eq!(
            first_met(&BETWEEN, |_| not_met() as Result<f64, _>),
            not_met()
        );
        // Another error would be the same for a looser curve.
        let overflow = || IntersectError::Geometry(GeometryError::Overflow);
        let made = |share| {
            if share < 1.0 {
                Err(overflow())
            } else {
                Ok(share)
            }
        };
        assert_eq!(first_met(&BETWEEN, made), Err(overflow()));
    }

    // The public API reaches the refusal only with shapes too large or far
    // off to round well; this covers each error it comes from.
    #[test]
    fn a_p_curve_that_cannot_be_had_is_a_typed_error() {
        for error in [
            PcurveError::OffSurface { error: 1.0 },
            PcurveError::Fit(FitError::UnsupportedSurface),
        ] {
            let refused = refusal(error);
            assert_eq!(refused, IntersectError::ToleranceNotMet {});
            assert_eq!(refused.to_string(), "no curve within the tolerance");
        }
        let overflow = PcurveError::Geometry(GeometryError::Overflow);
        let kept = IntersectError::Geometry(GeometryError::Overflow);
        assert_eq!(refusal(overflow), kept);
    }
}
