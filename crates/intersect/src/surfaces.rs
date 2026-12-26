//! What intersecting two surfaces computes: which pair it is, and the curves
//! and points of the pieces that the pair's own module finds.

mod arcs;
mod clip;
mod plane_cylinder;
mod plane_plane;

use crate::curve_surface::shift_into;
use crate::pcurve::{Pcurve, PcurveError, intersection_pcurve};
use crate::{
    Contact, Facing, IntersectError, IntersectionCurve, IntersectionPoint, SurfaceIntersection,
};
use geometry::{Curve, Cylinder, Line, ParameterRange, Plane, Point2, Point3, Surface, Vector3};
use numeric::Tolerance;
use plane_cylinder::Conic;
use std::f64::consts::TAU;
use std::sync::Arc;

/// Where `first` meets `second`, as a tolerant intersection of the patches
/// their domains cover.
///
/// Solved in closed form for two [`Plane`]s, and for a [`Plane`] with a
/// [`Cylinder`]. Two cylinders are [`IntersectError::UnsupportedSurface`].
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
/// [`IntersectError::UnsupportedSurface`] for two cylinders, for a cylinder
/// shorter than `tol` with a plane less than 45 degrees from its axis, and for
/// a circle or an ellipse on a cylinder of radius less than `tol`.
/// [`IntersectError::Geometry`] if a distance is too large for an `f64`.
/// [`IntersectError::ToleranceNotMet`] if a curve or its p-curve cannot be
/// had within `tol`, which takes shapes so large or so far off that `f64`
/// rounds by more than that. So does an ellipse so long, a plane almost along
/// the axis of a tall cylinder, that `64 eps` times its reach from the origin
/// of space is `tol` or more.
pub fn intersect_surfaces(
    first: &dyn Surface,
    second: &dyn Surface,
    tolerance: Tolerance,
) -> Result<SurfaceIntersection, IntersectError> {
    let kinds = (Kind::of(first)?, Kind::of(second)?);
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
        (Kind::Cylinder(_), Kind::Cylinder(_)) => return Err(IntersectError::UnsupportedSurface),
    };
    let mut curves = Vec::new();
    let mut points = Vec::new();
    for piece in pieces {
        match piece.curve(tolerance)? {
            Some(curve) => curves.push(record(curve, piece.contact, first, second, tolerance)?),
            None => {
                let point = piece.path.point(piece.from + (piece.to - piece.from) / 2.0);
                let uv = (kinds.0.parameters(point), kinds.1.parameters(point));
                points.push(IntersectionPoint::isolated(point, uv.0, uv.1));
            }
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

#[derive(Clone, Copy)]
enum Path {
    /// `origin + direction * t`.
    Line {
        origin: Point3,
        direction: Vector3,
    },
    Conic(Conic),
}

impl Path {
    fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Line { origin, direction } => *origin + *direction * t,
            Self::Conic(conic) => conic.point(t),
        }
    }
}

impl Piece {
    /// The curve of the piece, `None` if it is shorter than the tolerance.
    fn curve(
        &self,
        tolerance: Tolerance,
    ) -> Result<Option<Arc<dyn Curve + Send + Sync>>, IntersectError> {
        let (from, to) = (self.from, self.to);
        match self.path {
            Path::Line { direction, .. } => {
                let length = to - from;
                if tolerance.is_zero(length) || length < 0.0 {
                    return Ok(None);
                }
                let range = ParameterRange::new(0.0, length)?;
                let line = Line::new(self.path.point(from), direction, range, tolerance)?;
                Ok(Some(Arc::new(line)))
            }
            Path::Conic(conic) => conic.curve(from, to, tolerance),
        }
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
