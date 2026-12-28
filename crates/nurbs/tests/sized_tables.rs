//! Evaluation works in tables sized by the degree and the order asked for.
//! These tests stand on both sides of each size: degrees 7 and 8, orders 2
//! and 3, checked against direct computations.

use geometry::{Curve, Point3, Surface, Vector3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsSurface};

const DEGREES: [usize; 6] = [1, 3, 7, 8, 9, 25];
const PARAMETERS: [f64; 6] = [0.0, 0.1, 0.375, 0.5, 0.93, 1.0];

fn knots(degree: usize) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend([0.375, 0.75]);
    k.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn scattered(i: usize) -> f64 {
    ((i * 7919 + 13) % 101) as f64 / 101.0
}

/// The Cox-de Boor recursion, as written.
fn cox_de_boor(t: &[f64], i: usize, p: usize, u: f64, span: usize) -> f64 {
    if p == 0 {
        return if i == span { 1.0 } else { 0.0 };
    }
    let part = |from: f64, to: f64, value: f64| {
        if value == 0.0 {
            0.0
        } else {
            (u - from) / (to - from) * value
        }
    };
    part(t[i], t[i + p], cox_de_boor(t, i, p - 1, u, span))
        + part(
            t[i + p + 1],
            t[i + 1],
            cox_de_boor(t, i + 1, p - 1, u, span),
        )
}

#[test]
fn basis_functions_follow_the_recursion_at_every_table_size() {
    for degree in [1, 3, 7, 8, 9] {
        let knots = knots(degree);
        for u in PARAMETERS {
            let basis = knots.basis_functions(u).unwrap();
            assert_eq!(basis.values.len(), degree + 1);
            for (i, value) in (basis.first()..).zip(&basis.values) {
                let direct = cox_de_boor(knots.as_slice(), i, degree, u, basis.span);
                assert!(
                    (value - direct).abs() < 1e-13,
                    "degree {degree} u {u} basis {i}: {value} {direct}"
                );
            }
        }
    }
}

/// The derivative of a polynomial curve is the curve of one degree lower on
/// the differences of its control points.
#[test]
fn a_curve_derivative_is_the_curve_on_the_differences_at_every_table_size() {
    for degree in [2, 3, 7, 8, 9, 25] {
        let knots = knots(degree);
        let t = knots.as_slice();
        let points: Vec<Point3> = (0..knots.control_point_count())
            .map(|i| Point3::new(scattered(i), scattered(i + 40), scattered(i + 80)))
            .collect();
        let differences: Vec<Point3> = (0..points.len() - 1)
            .map(|i| {
                let by = degree as f64 / (t[i + degree + 1] - t[i + 1]);
                let (a, b) = (points[i], points[i + 1]);
                Point3::new(by * (b.x - a.x), by * (b.y - a.y), by * (b.z - a.z))
            })
            .collect();
        let lower = KnotVector::new(degree - 1, t[1..t.len() - 1].to_vec()).unwrap();
        let weights = vec![1.0; points.len()];
        let curve = NurbsCurve::new(knots.clone(), points, weights).unwrap();
        let weights = vec![1.0; differences.len()];
        let derivative = NurbsCurve::new(lower, differences, weights).unwrap();
        for u in PARAMETERS {
            let got = curve.derivatives(u, 1).unwrap().get(1).unwrap();
            let direct = derivative.point_at(u).unwrap();
            let miss = [got.x - direct.x, got.y - direct.y, got.z - direct.z];
            assert!(
                miss.iter().all(|m| m.abs() < 1e-9),
                "degree {degree} u {u}: {miss:?}"
            );
        }
    }
}

fn surface(p: usize, q: usize, lightest: f64) -> NurbsSurface {
    let (u, v) = (knots(p), knots(q));
    let count = u.control_point_count() * v.control_point_count();
    let points = (0..count)
        .map(|i| Point3::new(scattered(i), scattered(i + 300), scattered(i + 600)))
        .collect();
    let weights = (0..count)
        .map(|i| {
            if i % 5 == 0 {
                lightest
            } else {
                0.5 + scattered(i)
            }
        })
        .collect();
    NurbsSurface::new(u, v, points, weights).unwrap()
}

fn bits(v: Vector3) -> [u64; 3] {
    [v.x, v.y, v.z].map(f64::to_bits)
}

#[test]
fn a_surface_gives_the_same_partials_whatever_order_is_asked_for() {
    for p in DEGREES {
        for q in [1, 3, 7, 8] {
            for lightest in [0.25, 1e-60] {
                let surface = surface(p, q, lightest);
                for (u, v) in PARAMETERS.iter().zip(PARAMETERS.iter().rev()) {
                    let most = surface.derivatives(*u, *v, 3).unwrap();
                    for order in [1, 2] {
                        let fewer = surface.derivatives(*u, *v, order).unwrap();
                        assert_eq!(fewer.point(), most.point());
                        for i in 0..=order {
                            for j in 0..=order - i {
                                assert_eq!(
                                    fewer.get(i, j).map(bits),
                                    most.get(i, j).map(bits),
                                    "degrees {p} {q} at {u} {v} order {order}: {i} {j}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_surface_point_is_the_weighted_sum_at_every_table_size() {
    for p in DEGREES {
        for q in [1, 3, 7, 8] {
            let surface = surface(p, q, 0.25);
            let (us, vs) = (knots(p), knots(q));
            let across = vs.control_point_count();
            for (u, v) in PARAMETERS.iter().zip(PARAMETERS.iter().rev()) {
                let (bu, bv) = (us.basis_functions(*u), vs.basis_functions(*v));
                let (bu, bv) = (bu.unwrap(), bv.unwrap());
                let mut sum = [0.0; 4];
                for (i, a) in (bu.first()..).zip(&bu.values) {
                    for (j, b) in (bv.first()..).zip(&bv.values) {
                        let at = i * across + j;
                        let w = a * b * surface.weights()[at];
                        let c = surface.control_points()[at];
                        sum = [
                            sum[0] + w * c.x,
                            sum[1] + w * c.y,
                            sum[2] + w * c.z,
                            sum[3] + w,
                        ];
                    }
                }
                let got = surface.point_at(*u, *v).unwrap();
                let miss = [got.x, got.y, got.z];
                for k in 0..3 {
                    let direct = sum[k] / sum[3];
                    assert!(
                        (miss[k] - direct).abs() < 1e-13,
                        "degrees {p} {q} at {u} {v}: {} {direct}",
                        miss[k]
                    );
                }
            }
        }
    }
}
