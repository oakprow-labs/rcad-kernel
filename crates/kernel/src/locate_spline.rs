//! The part of `locate` that is particular to spline surfaces.

use geometry::{Curve, GeometryError, Point3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};

/// How many times an edge is halved at most to tell apart feet that are as
/// near as each other.
const HALVINGS: u32 = 6;

/// The point of the spline nearest to `point`.
///
/// Where two feet more than the tolerance apart are within it of the same
/// distance, which a point on the axis of symmetry of an arc is, the spline is
/// halved and each half is asked: the nearer foot of the halves is the nearest
/// of the whole. A tie that survives six halvings is an error, as at the centre
/// of a spline circle, where every point is as near.
pub(crate) fn foot_on_curve(
    curve: &NurbsCurve,
    point: Point3,
    tolerance: Tolerance,
) -> Result<Point3, GeometryError> {
    nearest(curve, point, tolerance, HALVINGS).map(|(_, foot)| foot)
}

/// The nearest foot of `curve` and its distance.
fn nearest(
    curve: &NurbsCurve,
    point: Point3,
    tolerance: Tolerance,
    halvings: u32,
) -> Result<(f64, Point3), GeometryError> {
    match curve.nearest_point(point, tolerance) {
        Ok(foot) => Ok((foot.distance, curve.evaluate(foot.parameter)?)),
        Err(tie @ GeometryError::AmbiguousNearest { .. }) if halvings > 0 => {
            let domain = curve.domain();
            let middle = 0.5 * (domain.start() + domain.end());
            let (first, second) = curve.split(middle).map_err(|_| tie)?;
            let first = nearest(&first, point, tolerance, halvings - 1)?;
            let second = nearest(&second, point, tolerance, halvings - 1)?;
            Ok(if second.0 < first.0 { second } else { first })
        }
        Err(e) => Err(e),
    }
}

/// The most that a step of one unit in `(u, v)` moves a point of the surface
/// in space, over the whole domain, or more: a bound, not the largest value.
///
/// A derivative of a spline is a spline of lower degree over the differences of
/// its control points, each over the knot span they are tied to, so its length
/// is at most the longest such difference. For a rational surface `S = A / w`,
/// `S_u = (A_u - w_u S) / w`, and the same holds for the weighted points `A`
/// and the weights `w`, with `S` within the longest control point from the
/// origin and `w` at least the smallest weight. A step of `d` in `(u, v)` is at
/// most `hypot(rate_u, rate_v) * d` in space.
pub(crate) fn speed(surface: &NurbsSurface) -> f64 {
    let points = surface.control_points();
    let weights = surface.weights();
    let reach = points
        .iter()
        .map(|p| length([p.x, p.y, p.z]))
        .fold(0.0, f64::max);
    let floor = weights.iter().copied().fold(f64::INFINITY, f64::min);
    let (nu, nv) = (
        surface.u_knots().control_point_count(),
        surface.v_knots().control_point_count(),
    );
    let weighted = |at: usize| -> ([f64; 3], f64) {
        let (Point3 { x, y, z }, w) = (points[at], weights[at]);
        ([w * x, w * y, w * z], w)
    };
    let rate = |knots: &KnotVector,
                count: usize,
                others: usize,
                index: &dyn Fn(usize, usize) -> usize| {
        let degree = knots.degree() as f64;
        let (mut moved, mut grown) = (0.0_f64, 0.0_f64);
        for other in 0..others {
            for i in 0..count - 1 {
                // Never zero: a clamped knot vector repeats an interior knot at
                // most `degree` times, and the ends are `degree + 1` apart.
                let span = knots.as_slice()[i + knots.degree() + 1] - knots.as_slice()[i + 1];
                let ((a, wa), (b, wb)) = (weighted(index(i, other)), weighted(index(i + 1, other)));
                moved = moved.max(degree * length([b[0] - a[0], b[1] - a[1], b[2] - a[2]]) / span);
                grown = grown.max(degree * (wb - wa).abs() / span);
            }
        }
        (moved + grown * reach) / floor
    };
    let along_u = rate(surface.u_knots(), nu, nv, &|i, j| i * nv + j);
    let along_v = rate(surface.v_knots(), nv, nu, &|j, i| i * nv + j);
    along_u.hypot(along_v)
}

fn length(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::Surface;

    fn bilinear(net: [Point3; 4], weights: [f64; 4]) -> NurbsSurface {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(knots(), knots(), net.to_vec(), weights.to_vec()).unwrap()
    }

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    /// The largest of `hypot(|S_u|, |S_v|)` over a grid of the domain.
    fn sampled(surface: &NurbsSurface) -> f64 {
        let (us, vs) = (surface.u_domain(), surface.v_domain());
        let mut most = 0.0_f64;
        for i in 0..=50 {
            for j in 0..=50 {
                let u = us.start() + us.length() * f64::from(i) / 50.0;
                let v = vs.start() + vs.length() * f64::from(j) / 50.0;
                let d = surface.derivatives(u, v, 1).unwrap();
                let (su, sv) = (d.get(1, 0).unwrap(), d.get(0, 1).unwrap());
                most = most.max(su.length().hypot(sv.length()));
            }
        }
        most
    }

    #[test]
    fn the_speed_of_a_parallelogram_is_the_hypotenuse_of_its_sides() {
        let flat = bilinear(
            [
                p(0.0, 0.0, 0.0),
                p(0.0, 40.0, 0.0),
                p(40.0, 0.0, 30.0),
                p(40.0, 40.0, 30.0),
            ],
            [1.0; 4],
        );
        assert_eq!(speed(&flat), 50.0_f64.hypot(40.0));
        // One side only.
        let strip = bilinear(
            [
                p(0.0, 0.0, 0.0),
                p(0.0, 0.0, 0.0),
                p(3.0, 0.0, 4.0),
                p(3.0, 0.0, 4.0),
            ],
            [1.0; 4],
        );
        assert_eq!(speed(&strip), 5.0);
    }

    #[test]
    fn a_common_scale_of_the_weights_does_not_change_the_speed() {
        let net = [
            p(0.0, 0.0, 0.0),
            p(1.0, 5.0, 0.0),
            p(6.0, 0.0, 2.0),
            p(7.0, 6.0, 1.0),
        ];
        let one = speed(&bilinear(net, [1.0; 4]));
        let eight = speed(&bilinear(net, [8.0; 4]));
        assert!((one - eight).abs() <= 1e-12 * one);
    }

    #[test]
    fn the_speed_is_at_least_the_fastest_step_sampled_and_not_far_above() {
        let heavy = bilinear(
            [
                p(0.0, 0.0, 0.0),
                p(0.0, 4.0, 0.0),
                p(4.0, 0.0, 1.0),
                p(5.0, 5.0, 3.0),
            ],
            [1.0, 3.0, 0.5, 2.0],
        );
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut net = Vec::new();
        for (i, row) in [[0.0, 1.0, 0.0], [2.0, 4.0, 2.0], [0.0, 1.0, 0.0]]
            .iter()
            .enumerate()
        {
            for (j, z) in row.iter().enumerate() {
                net.push(p(3.0 * i as f64, 2.0 * j as f64, *z));
            }
        }
        let dome = NurbsSurface::new(knots(), knots(), net, vec![1.0; 9]).unwrap();
        // The weights make `S_u` longer than `A_u / w` here, in either
        // direction: `A` does not move along u at all, and `S` runs from 10 to
        // 5, or from 5 to 10.
        let pulled = bilinear(
            [
                p(10.0, 0.0, 0.0),
                p(10.0, 1.0, 0.0),
                p(5.0, 0.0, 0.0),
                p(5.0, 1.0, 0.0),
            ],
            [1.0, 1.0, 2.0, 2.0],
        );
        let pushed = bilinear(
            [
                p(5.0, 0.0, 0.0),
                p(5.0, 1.0, 0.0),
                p(10.0, 0.0, 0.0),
                p(10.0, 1.0, 0.0),
            ],
            [2.0, 2.0, 1.0, 1.0],
        );
        for surface in [heavy, dome, pulled, pushed] {
            let (bound, found) = (speed(&surface), sampled(&surface));
            assert!(bound >= found, "{bound} {found}");
            assert!(bound <= 4.0 * found, "{bound} {found}");
        }
    }

    #[test]
    fn a_unit_grid_net_has_the_speed_of_its_derivative_net() {
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net: Vec<Point3> = (0..9)
            .map(|k| p(f64::from(k / 3), f64::from(k % 3), 0.0))
            .collect();
        let surface = NurbsSurface::new(knots(), knots(), net, vec![1.0; 9]).unwrap();
        // A grid with a step of 1 in each control net direction, over a
        // domain of 1: the derivative net steps are 2 each.
        assert_eq!(speed(&surface), 2.0_f64.hypot(2.0));
        assert!(speed(&surface).is_finite());
    }
}
