//! Whether the surface stays at one vertex all along the path of a
//! [`CollapsedSideMarker`](crate::CollapsedSideMarker).
//!
//! Every path is sampled. Between the samples, a straight path at constant `u`
//! or `v` is decided by where it is farthest from the vertex:
//!
//! - on a plane, and along a ruling of a cylinder or a cone, that is an end;
//! - on the circles of a cylinder, a cone, a sphere or a torus, it is an end
//!   or the point across from the vertex, which has a closed form;
//! - on a spline surface, the distance is bounded from the control points.
//!
//! Any other path is only sampled.

use crate::MisfitKind;
use crate::geometric::{point, sample_in_domain, sample_times};
use crate::measure::UNIT_ROUNDOFF;
use geometry::{
    Cone, Curve, Curve2, Cylinder, Line2, ParameterRange, Point2, Point3, Sphere, Surface, Torus,
};
use numeric::{Tolerance, coincident};
use nurbs::{NurbsCurve, NurbsSurface};
use std::f64::consts::TAU;

/// How many times a piece of a spline side is halved before it is refused.
const HALVINGS: usize = 4;

/// The ratio of two weights past which the proof halves the piece instead:
/// 2^-200. Products of two weights above it lose no digits.
const LIGHTEST: f64 = 6.223015277861142e-61;

const NOT_EVALUABLE: (MisfitKind, f64) = (MisfitKind::NotEvaluable, f64::INFINITY);

/// That `path` stays in the surface's domain and the surface along it strictly
/// within the tolerance of `vertex`. Otherwise what is wrong, and by how much.
pub(crate) fn check_path(
    path: &(dyn Curve2 + Send + Sync),
    surface: &(dyn Surface + Send + Sync),
    vertex: Point3,
    at: Tolerance,
) -> Result<(), (MisfitKind, f64)> {
    let times = sample_times(path.domain(), path.breaks());
    let samples = sample_in_domain(path, surface, times).map_err(|(kind, by, _)| (kind, by))?;
    let mut points: Vec<Point2> = samples.into_iter().map(|(_, uv)| uv).collect();
    let line = if path.as_any().is::<Line2>() {
        Straight::between(points[0], points[points.len() - 1])
    } else {
        None
    };
    if let Some(line) = &line {
        points.extend(line.across_from(surface, vertex)?);
    }

    let mut farthest = 0.0_f64;
    let mut stays = true;
    for uv in points {
        let on_surface = surface.evaluate(uv.u, uv.v).map_err(|_| NOT_EVALUABLE)?;
        stays &= coincident(point(on_surface), point(vertex), at).ok_or(NOT_EVALUABLE)?;
        farthest = farthest.max((on_surface - vertex).length());
    }
    if !stays {
        return Err((MisfitKind::CollapsedSideOffVertex, farthest));
    }
    if let (Some(line), Some(spline)) = (line, surface.as_any().downcast_ref::<NurbsSurface>()) {
        let side = line.side_of(spline).ok_or(NOT_EVALUABLE)?;
        prove(&side, vertex, at, HALVINGS)
            .map_err(|farthest| (MisfitKind::CollapsedSideOffVertex, farthest))?;
    }
    Ok(())
}

/// A straight path at constant `u` or `v`, that is not one point.
struct Straight {
    along_u: bool,
    /// The parameter that stays.
    level: f64,
    /// The one that goes from `from` to `to`.
    from: f64,
    to: f64,
}

impl Straight {
    /// The path of a `Line2` with these ends. It is monotone in each
    /// parameter, rounding included, so one that is equal at the ends stays.
    fn between(a: Point2, b: Point2) -> Option<Self> {
        let (along_u, level, from, to) = if a.v == b.v {
            (true, a.v, a.u, b.u)
        } else if a.u == b.u {
            (false, a.u, a.v, b.v)
        } else {
            return None;
        };
        (from != to).then_some(Self {
            along_u,
            level,
            from,
            to,
        })
    }

    fn at(&self, parameter: f64) -> Point2 {
        if self.along_u {
            Point2::new(parameter, self.level)
        } else {
            Point2::new(self.level, parameter)
        }
    }

    /// Where on the path the surface is farthest from the vertex, unless that
    /// is an end, if the path is an arc of a circle by its angle. If the
    /// farthest point of the whole circle is not on the path, an end.
    ///
    /// With `S` at the start and `s` the angle from there, the point is
    /// `c - S'' cos(s) + S' sin(s)`, where `c = S + S''` is the centre. Its
    /// distance to the vertex is largest where `(c - vertex)` dotted with it
    /// is.
    fn across_from(
        &self,
        surface: &(dyn Surface + Send + Sync),
        vertex: Point3,
    ) -> Result<Option<Point2>, (MisfitKind, f64)> {
        let shape = surface.as_any();
        let round_in_v = shape.is::<Sphere>() || shape.is::<Torus>();
        let round_in_u = round_in_v || shape.is::<Cylinder>() || shape.is::<Cone>();
        if !(if self.along_u { round_in_u } else { round_in_v }) {
            return Ok(None);
        }
        let start = self.at(self.from);
        let slopes = surface
            .derivatives(start.u, start.v, 2)
            .map_err(|_| NOT_EVALUABLE)?;
        let partial = |k| {
            if self.along_u {
                slopes.get(k, 0)
            } else {
                slopes.get(0, k)
            }
        };
        let (Some(first), Some(second)) = (partial(1), partial(2)) else {
            return Err(NOT_EVALUABLE);
        };
        let to_centre = slopes.point() + second - vertex;
        let angle = to_centre
            .dot(first)
            .atan2(-to_centre.dot(second))
            .rem_euclid(TAU);
        // A path that falls meets the same point after the rest of the turn.
        let across = if self.from < self.to {
            (self.from + angle).min(self.to)
        } else {
            (self.from + (angle - TAU)).max(self.to)
        };
        Ok(Some(self.at(across)))
    }

    /// The curve that a spline surface follows along the path.
    fn side_of(&self, surface: &NurbsSurface) -> Option<NurbsCurve> {
        let whole = if self.along_u {
            surface.curve_at_v(self.level)
        } else {
            surface.curve_at_u(self.level)
        };
        let part = ParameterRange::new(self.from.min(self.to), self.from.max(self.to));
        whole.ok()?.restrict(part.ok()?).ok()
    }
}

/// That the curve stays strictly within the tolerance of the vertex. Otherwise
/// the distance to the farthest control point of the pieces that could not be
/// shown to, which is at least the tolerance.
///
/// The control points decide if they are all within it, since the weights are
/// positive. If not, the curve is cut at its knots, and each piece that
/// [`bound_holds`] does not settle is halved, up to `halvings` times.
fn prove(curve: &NurbsCurve, vertex: Point3, at: Tolerance, halvings: usize) -> Result<(), f64> {
    let controls = curve.control_points();
    if controls
        .iter()
        .all(|&p| coincident(point(p), point(vertex), at) == Some(true))
    {
        return Ok(());
    }
    let knots = curve.breaks();
    let (cut, halvings) = if let Some(&knot) = knots.get(knots.len() / 2) {
        (Some(knot), halvings)
    } else if bound_holds(curve, vertex, at.linear()) {
        return Ok(());
    } else if halvings > 0 {
        let domain = curve.domain();
        (Some(domain.start() + domain.length() / 2.0), halvings - 1)
    } else {
        (None, 0)
    };
    let Some((before, after)) = cut.and_then(|cut| curve.split(cut).ok()) else {
        let gaps = controls.iter().map(|&p| (p - vertex).length());
        return Err(gaps.fold(0.0, f64::max));
    };
    match (
        prove(&before, vertex, at, halvings),
        prove(&after, vertex, at, halvings),
    ) {
        (Err(a), Err(b)) => Err(a.max(b)),
        (first, second) => first.and(second),
    }
}

/// Whether a curve of one polynomial piece is within `limit` of the vertex by
/// the signs of a Bernstein polynomial. `false` proves nothing.
///
/// With `q` the control points from the vertex and `w` the weights, the sign
/// of `|C - vertex|^2 - limit^2` is that of the polynomial of degree `2 p`
/// whose coefficient `m` is, up to a positive factor, the sum over
/// `i + j = m` of `binomial(p, i) binomial(p, j) w_i w_j (q_i . q_j - limit^2)`.
/// If all of them are negative, so is the polynomial. Each must be so by more
/// than the rounding of its own sum.
fn bound_holds(curve: &NurbsCurve, vertex: Point3, limit: f64) -> bool {
    let p = curve.degree();
    let heaviest = curve.weights().iter().copied().fold(0.0, f64::max);
    let weights: Vec<f64> = curve.weights().iter().map(|w| w / heaviest).collect();
    if weights.iter().any(|&w| w < LIGHTEST) {
        return false;
    }
    let from_vertex: Vec<[f64; 3]> = curve
        .control_points()
        .iter()
        .map(|&c| c - vertex)
        .map(|q| [q.x, q.y, q.z])
        .collect();
    // Two each for the weights and the gaps, one per term of the sum, and a
    // few for the products; the binomials are exact up to `MAX_DEGREE`.
    let roundoff = (8 * p + 16) as f64 * UNIT_ROUNDOFF;
    (0..=2 * p).all(|m| {
        let (mut allowed, mut reached, mut size) = (0.0, 0.0, 0.0);
        for i in m.saturating_sub(p)..=p.min(m) {
            let j = m - i;
            let factor = binomial(p, i) * binomial(p, j) * weights[i] * weights[j];
            let products = [0, 1, 2].map(|k| from_vertex[i][k] * from_vertex[j][k]);
            allowed += factor * limit * limit;
            reached += factor * products.iter().sum::<f64>();
            size += factor * products.iter().map(|x| x.abs()).sum::<f64>();
        }
        reached + roundoff * (size + allowed) < allowed
    })
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}
