//! Behavioural tests for the least-squares fits: small systems solved by
//! hand, splines recovered from their own samples, the condition a least
//! residual must meet, exact ends, and every refusal at its bound.
//!
//! At most `degree` derivatives are accepted at an end, and the two ends may
//! fix exactly as many control points as there are (`<=` both times).

use crate::support;

use geometry::{Curve, Curve2, Point2, Point3, Vector2, Vector3};
use nurbs::KnotVector;
use rcad_fit::{
    EndCondition, FitError, least_squares_control_points, least_squares_curve,
    least_squares_curve_2d,
};
use support::{Random, column_bits, naive_basis, naive_spline};

const EPS: f64 = f64::EPSILON;

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

/// Clamped knots with the given interior ones.
fn clamped(degree: usize, start: f64, interior: &[f64], end: f64) -> KnotVector {
    let mut k = vec![start; degree + 1];
    k.extend_from_slice(interior);
    k.extend(vec![end; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn column(values: &[f64]) -> Vec<[f64; 1]> {
    values.iter().map(|&v| [v]).collect()
}

fn fixed<'a, const K: usize>(
    position: [f64; K],
    derivatives: &'a [[f64; K]],
) -> EndCondition<'a, [f64; K]> {
    EndCondition::Fixed {
        position,
        derivatives,
    }
}

fn assert_near(found: &[[f64; 1]], expected: &[f64], tol: f64) {
    assert_eq!(found.len(), expected.len());
    for (f, e) in found.iter().zip(expected) {
        assert!((f[0] - e).abs() <= tol, "{found:?} is not {expected:?}");
    }
}

/// The `order`-th derivative of basis function `j`, by the textbook formula
/// for the derivative of a basis function in terms of two of one degree less.
fn naive_basis_derivative(k: &[f64], j: usize, p: usize, order: usize, t: f64) -> f64 {
    if order == 0 {
        return naive_basis(k, j, p, t);
    }
    let part = |width: f64, j: usize| {
        if width == 0.0 {
            0.0
        } else {
            naive_basis_derivative(k, j, p - 1, order - 1, t) / width
        }
    };
    p as f64 * (part(k[j + p] - k[j], j) - part(k[j + p + 1] - k[j + 1], j + 1))
}

fn naive_derivative<const K: usize>(
    k: &KnotVector,
    control: &[[f64; K]],
    order: usize,
    t: f64,
) -> [f64; K] {
    let mut sum = [0.0; K];
    for (j, c) in control.iter().enumerate() {
        let basis = naive_basis_derivative(k.as_slice(), j, k.degree(), order, t);
        for d in 0..K {
            sum[d] += basis * c[d];
        }
    }
    sum
}

/// `p! / (p - k)!`.
fn falling(p: usize, k: usize) -> f64 {
    (0..k).map(|i| (p - i) as f64).product()
}

fn random_rows<const K: usize>(random: &mut Random, count: usize, size: f64) -> Vec<[f64; K]> {
    (0..count)
        .map(|_| std::array::from_fn(|_| random.between(-size, size)))
        .collect()
}

/// `count` parameters evenly spread over the knots' domain, ends included.
fn spread(k: &KnotVector, count: usize) -> Vec<f64> {
    let domain = k.domain();
    let last = count - 1;
    (0..count)
        .map(|i| {
            if i == last {
                domain.end()
            } else {
                domain.start() + (domain.end() - domain.start()) * i as f64 / last as f64
            }
        })
        .collect()
}

// ---- by hand ----

#[test]
fn a_regression_line() {
    // y = a + b t through (0, 0), (1/4, 1), (3/4, 1), (1, 4): the means are
    // 1/2 and 3/2, the slope 2 / (5/8) = 3.2 and y(0) = -0.1.
    let k = knots(1, &[0.0, 0.0, 1.0, 1.0]);
    let t = [0.0, 0.25, 0.75, 1.0];
    let y = column(&[0.0, 1.0, 1.0, 4.0]);
    let free =
        least_squares_control_points(&k, &t, &y, EndCondition::Free, EndCondition::Free).unwrap();
    assert_near(&free, &[-0.1, 3.1], 1e-14);

    // Through the origin the slope is sum(t y) / sum(t^2) = 5 / (13/8).
    let through =
        least_squares_control_points(&k, &t, &y, fixed([0.0], &[]), EndCondition::Free).unwrap();
    assert_near(&through, &[0.0, 40.0 / 13.0], 1e-14);
    assert_eq!(through[0][0].to_bits(), 0.0f64.to_bits());
}

#[test]
fn one_free_point_between_fixed_ends() {
    // The middle function is 1/2, 1, 1/2 at the inner parameters:
    // (1/2 + 2 + 3/2) / (1/4 + 1 + 1/4) = 8/3. The rows at the ends see only
    // the fixed control points, so they have no effect, however large.
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let t = [0.0, 0.5, 1.0, 1.5, 2.0];
    let mut answers = Vec::new();
    for at_ends in [9.0, 0.0, 1e300] {
        let y = column(&[at_ends, 1.0, 2.0, 3.0, at_ends]);
        let c =
            least_squares_control_points(&k, &t, &y, fixed([0.0], &[]), fixed([0.0], &[])).unwrap();
        assert_near(&c, &[0.0, 8.0 / 3.0, 0.0], 1e-14);
        assert_eq!((c[0], c[2]), ([0.0], [0.0]));
        answers.push(c);
    }
    assert!(answers.windows(2).all(|w| w[0] == w[1]));
}

#[test]
fn end_conditions_alone_determine_a_bezier_curve() {
    // Degree 5 on [0, 2]: steps of 2/5 for the first derivative and 2/4 for
    // the second. From the start 1, 1 + 2, then 3 + 0.4 (5 + 0.5 * 10) = 7;
    // from the end 4, 4 - 2, then 2 - 0.4 (5 - 0.5 * 10) = 2.
    let k = clamped(5, 0.0, &[], 2.0);
    let c = least_squares_control_points::<1>(
        &k,
        &[],
        &[],
        fixed([1.0], &[[5.0], [10.0]]),
        fixed([4.0], &[[5.0], [10.0]]),
    )
    .unwrap();
    assert_near(&c, &[1.0, 3.0, 7.0, 2.0, 2.0, 4.0], 4.0 * EPS * 7.0);

    // Cubic on [0, 3]: the steps are 1.
    let k = clamped(3, 0.0, &[], 3.0);
    let c = least_squares_control_points::<1>(
        &k,
        &[],
        &[],
        fixed([0.0], &[[1.0]]),
        fixed([2.0], &[[5.0]]),
    )
    .unwrap();
    assert_near(&c, &[0.0, 1.0, -3.0, 2.0], 4.0 * EPS * 3.0);
}

#[test]
fn every_row_at_an_equal_parameter_counts() {
    // Each control point is alone at its parameter, so it is the mean of the
    // rows there.
    let k = knots(1, &[0.0, 0.0, 1.0, 1.0]);
    let twice = least_squares_control_points(
        &k,
        &[0.0, 0.0, 1.0, 1.0, 1.0],
        &column(&[1.0, 4.0, 2.0, 3.0, 10.0]),
        EndCondition::Free,
        EndCondition::Free,
    )
    .unwrap();
    assert_near(&twice, &[2.5, 5.0], 1e-14);

    // A line through three parameters. The mean parameter is 1/2, the mean
    // row 4/5 and the slope 1. One row of 1 in place of the three in the
    // middle would give 1/6 and 7/6.
    let line = least_squares_control_points(
        &k,
        &[0.0, 0.5, 0.5, 0.5, 1.0],
        &column(&[0.0, 0.0, 0.0, 3.0, 1.0]),
        EndCondition::Free,
        EndCondition::Free,
    )
    .unwrap();
    assert_near(&line, &[0.3, 1.3], 1e-14);
}

// ---- a known spline ----

/// Increasing knots from -2 with spans of 0.3 to 1.3, one of them double if
/// `double`.
fn random_knots(random: &mut Random, degree: usize, interior: usize, double: bool) -> KnotVector {
    let mut at = -2.0;
    let mut inside = Vec::new();
    for i in 0..interior {
        at += random.between(0.3, 1.3);
        inside.push(at);
        if double && i == interior / 2 {
            inside.push(at);
        }
    }
    clamped(degree, -2.0, &inside, at + random.between(0.3, 1.3))
}

fn recover<const K: usize>(
    random: &mut Random,
    mut fit: impl FnMut(
        &KnotVector,
        &[f64],
        &[[f64; K]],
        EndCondition<'_, [f64; K]>,
        EndCondition<'_, [f64; K]>,
    ) -> Vec<[f64; K]>,
) {
    for degree in [1, 2, 3, 5] {
        for interior in [0, 1, 4, 9] {
            for double in [false, true] {
                if double && (degree == 1 || interior == 0) {
                    continue;
                }
                let k = random_knots(random, degree, interior, double);
                let n = k.control_point_count();
                let control: Vec<[f64; K]> = random_rows(random, n, 1.0);
                let t = spread(&k, 10 * n);
                let rows: Vec<[f64; K]> = t
                    .iter()
                    .map(|&t| naive_spline(k.as_slice(), degree, &control, t))
                    .collect();
                let at = |order, t| naive_derivative(&k, &control, order, t);
                let (a, b) = (k.domain().start(), k.domain().end());

                // As many derivatives at each end as the degree and the
                // number of control points allow, up to two.
                let s = degree.min(2).min(n - 2);
                let e = degree.min(2).min(n - 2 - s);
                let starts: Vec<_> = (1..=s).map(|order| at(order, a)).collect();
                let ends: Vec<_> = (1..=e).map(|order| at(order, b)).collect();
                let forms = [
                    (EndCondition::Free, EndCondition::Free),
                    (fixed(control[0], &starts[..s.min(1)]), EndCondition::Free),
                    (fixed(control[0], &starts), fixed(control[n - 1], &ends)),
                ];
                for (form, (start, end)) in forms.into_iter().enumerate() {
                    let found = fit(&k, &t, &rows, start, end);
                    assert_eq!(found.len(), n);
                    for (j, (f, c)) in found.iter().zip(&control).enumerate() {
                        for d in 0..K {
                            assert!(
                                (f[d] - c[d]).abs() <= 1e-13,
                                "degree {degree}, {n} points, double {double}, form {form}, \
                                 point {j}: {} is not {}",
                                f[d],
                                c[d]
                            );
                        }
                    }
                }
            }
        }
    }
}

fn point3(r: [f64; 3]) -> Point3 {
    Point3::new(r[0], r[1], r[2])
}

fn vector3(r: &[f64; 3]) -> Vector3 {
    Vector3::new(r[0], r[1], r[2])
}

fn point2(r: [f64; 2]) -> Point2 {
    Point2::new(r[0], r[1])
}

fn vector2(r: &[f64; 2]) -> Vector2 {
    Vector2::new(r[0], r[1])
}

/// An end condition on rows as a position and a list of derivatives.
fn parts<'a, const K: usize>(
    end: EndCondition<'a, [f64; K]>,
) -> Option<([f64; K], &'a [[f64; K]])> {
    match end {
        EndCondition::Free => None,
        EndCondition::Fixed {
            position,
            derivatives,
        } => Some((position, derivatives)),
    }
}

fn fit_3d(
    k: &KnotVector,
    t: &[f64],
    rows: &[[f64; 3]],
    start: EndCondition<'_, [f64; 3]>,
    end: EndCondition<'_, [f64; 3]>,
) -> nurbs::NurbsCurve {
    let points: Vec<_> = rows.iter().map(|&r| point3(r)).collect();
    let vectors = |end| {
        parts(end)
            .map(|(_, d)| d.iter().map(vector3).collect::<Vec<_>>())
            .unwrap_or_default()
    };
    let (starts, ends) = (vectors(start), vectors(end));
    let condition = |end, derivatives| match parts(end) {
        None => EndCondition::Free,
        Some((position, _)) => EndCondition::Fixed {
            position: point3(position),
            derivatives,
        },
    };
    let curve = least_squares_curve(
        k.clone(),
        t,
        &points,
        condition(start, starts.as_slice()),
        condition(end, ends.as_slice()),
    )
    .unwrap();
    assert_eq!(curve.knots(), k);
    assert!(curve.weights().iter().all(|&w| w == 1.0));
    curve
}

fn fit_2d(
    k: &KnotVector,
    t: &[f64],
    rows: &[[f64; 2]],
    start: EndCondition<'_, [f64; 2]>,
    end: EndCondition<'_, [f64; 2]>,
) -> nurbs::NurbsCurve2 {
    let points: Vec<_> = rows.iter().map(|&r| point2(r)).collect();
    let vectors = |end| {
        parts(end)
            .map(|(_, d)| d.iter().map(vector2).collect::<Vec<_>>())
            .unwrap_or_default()
    };
    let (starts, ends) = (vectors(start), vectors(end));
    let condition = |end, derivatives| match parts(end) {
        None => EndCondition::Free,
        Some((position, _)) => EndCondition::Fixed {
            position: point2(position),
            derivatives,
        },
    };
    let curve = least_squares_curve_2d(
        k.clone(),
        t,
        &points,
        condition(start, starts.as_slice()),
        condition(end, ends.as_slice()),
    )
    .unwrap();
    assert_eq!(curve.knots(), k);
    assert!(curve.weights().iter().all(|&w| w == 1.0));
    curve
}

#[test]
fn a_known_spline_is_recovered_in_space() {
    recover::<3>(&mut Random::new(0x31a), |k, t, rows, start, end| {
        fit_3d(k, t, rows, start, end)
            .control_points()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect()
    });
}

#[test]
fn a_known_spline_is_recovered_in_the_plane() {
    recover::<2>(&mut Random::new(0x31b), |k, t, rows, start, end| {
        fit_2d(k, t, rows, start, end)
            .control_points()
            .iter()
            .map(|p| [p.u, p.v])
            .collect()
    });
}

// ---- the least residual ----

#[test]
fn the_residual_is_orthogonal_to_every_free_function() {
    // A least residual has no part along any function the fit may still
    // change. This holds however the system was solved.
    let mut random = Random::new(0x31c);
    for repeated in [false, true] {
        for _ in 0..20 {
            let k = random_knots(&mut random, 3, 5, false);
            let mut t = spread(&k, 60);
            if repeated {
                t[20] = t[21];
            }
            let rows: Vec<[f64; 2]> = random_rows(&mut random, 60, 1.0);
            let slope = random_rows(&mut random, 1, 1.0);
            let c = least_squares_control_points(
                &k,
                &t,
                &rows,
                fixed(rows[0], &slope),
                EndCondition::Free,
            )
            .unwrap();
            let residuals: Vec<[f64; 2]> = t
                .iter()
                .zip(&rows)
                .map(|(&t, r)| {
                    let at = naive_spline(k.as_slice(), 3, &c, t);
                    std::array::from_fn(|d| r[d] - at[d])
                })
                .collect();
            for d in 0..2 {
                let norm = residuals.iter().map(|r| r[d] * r[d]).sum::<f64>().sqrt();
                assert!(norm > 0.1, "{norm}");
                for j in 2..k.control_point_count() {
                    let basis = t.iter().map(|&t| naive_basis(k.as_slice(), j, 3, t));
                    let (mut along, mut size) = (0.0, 0.0);
                    for (b, r) in basis.zip(&residuals) {
                        along += b * r[d];
                        size += b;
                    }
                    assert!(along.abs() <= 1e-13 * size, "function {j}: {along}");
                }
            }
        }
    }
}

// ---- the ends ----

#[test]
fn end_derivatives_are_met_whatever_the_data() {
    let mut random = Random::new(0x31d);
    for degree in [2, 3, 5] {
        let most = degree.min(3);
        for s in 0..=most {
            for e in 0..=most {
                for interior in [5, 8] {
                    let k = random_knots(&mut random, degree, interior, false);
                    let t = spread(&k, 60);
                    let rows: Vec<[f64; 3]> = random_rows(&mut random, 60, 1.0);
                    let ends: Vec<[f64; 3]> = random_rows(&mut random, 2, 1.0);
                    let starts: Vec<[f64; 3]> = random_rows(&mut random, s, 4.0);
                    let stops: Vec<[f64; 3]> = random_rows(&mut random, e, 4.0);
                    let curve = fit_3d(
                        &k,
                        &t,
                        &rows,
                        fixed(ends[0], &starts),
                        fixed(ends[1], &stops),
                    );
                    let c = curve.control_points();
                    assert_eq!(c[0], point3(ends[0]));
                    assert_eq!(c[c.len() - 1], point3(ends[1]));
                    let size = c
                        .iter()
                        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
                        .fold(0.0, f64::max);
                    let u = k.as_slice();
                    let last = u.len() - 1 - degree;
                    for (at, span, wanted) in [
                        (u[0], u[degree + 1] - u[0], &starts),
                        (u[last], u[last] - u[last - 1], &stops),
                    ] {
                        let found = curve.derivatives(at, most).unwrap();
                        for (i, w) in wanted.iter().enumerate() {
                            let order = i + 1;
                            let tol = 32.0 * EPS * size * falling(degree, order)
                                / span.powi(order as i32);
                            let v = found.get(order).unwrap();
                            for (v, w) in [v.x, v.y, v.z].into_iter().zip(w) {
                                assert!(
                                    (v - w).abs() <= tol,
                                    "degree {degree}, order {order}: {v} is not {w}"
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
fn a_prescribed_curvature_is_met() {
    // |C' x C''| / |C'|^3 = 2 (4/5) / 8 = 1/5.
    let mut random = Random::new(0x31e);
    for _ in 0..20 {
        let k = random_knots(&mut random, 3, 6, false);
        let t = spread(&k, 60);
        let rows: Vec<[f64; 2]> = random_rows(&mut random, 60, 1.0);
        let derivatives = |angle: f64| {
            let (sin, cos) = angle.sin_cos();
            [[2.0 * cos, 2.0 * sin], [-0.8 * sin, 0.8 * cos]]
        };
        let start = derivatives(random.between(0.0, 6.0));
        let end = derivatives(random.between(0.0, 6.0));
        let curve = fit_2d(&k, &t, &rows, fixed(rows[0], &start), fixed(rows[59], &end));
        for at in [k.domain().start(), k.domain().end()] {
            let d = curve.derivatives(at, 2).unwrap();
            let (c1, c2) = (d.get(1).unwrap(), d.get(2).unwrap());
            let cross = (c1.u * c2.v - c1.v * c2.u).abs();
            let curvature = cross / c1.u.hypot(c1.v).powi(3);
            assert!((curvature - 0.2).abs() <= 1e-12, "{curvature}");
        }
    }
}

// ---- columns ----

#[test]
fn each_column_is_fitted_on_its_own() {
    let mut random = Random::new(0x31f);
    let k = random_knots(&mut random, 3, 6, true);
    let t = spread(&k, 50);
    let rows: Vec<[f64; 4]> = (0..50)
        .map(|_| {
            [
                random.between(-1.0, 1.0),
                random.between(-1e3, 1e3),
                0.1,
                0.7,
            ]
        })
        .collect();
    let position = [0.3, -20.0, 0.1, 0.7];
    let slope = [[1.0, 2.0, 0.0, 0.0]];
    for free in [false, true] {
        let start = if free {
            EndCondition::Free
        } else {
            fixed(position, &slope)
        };
        let all = least_squares_control_points(&k, &t, &rows, start, EndCondition::Free).unwrap();
        for d in 0..4 {
            let alone: Vec<[f64; 1]> = rows.iter().map(|r| [r[d]]).collect();
            let slope = [[slope[0][d]]];
            let start = if free {
                EndCondition::Free
            } else {
                fixed([position[d]], &slope)
            };
            let one =
                least_squares_control_points(&k, &t, &alone, start, EndCondition::Free).unwrap();
            assert_eq!(column_bits(&all, d), column_bits(&one, 0), "column {d}");
        }
        assert!(all.iter().all(|c| c[2] == 0.1 && c[3] == 0.7));
    }
}

#[test]
fn a_constant_column_is_kept_bit_for_bit() {
    // Zero has a sign, so it is compared by its bits too.
    let mut random = Random::new(0x320);
    let k = random_knots(&mut random, 3, 6, false);
    let t = spread(&k, 50);
    for value in [0.1, -0.7, 1e300, 5e-324, 0.0, -0.0] {
        let rows = vec![[value]; 50];
        let zeros = [[0.0], [0.0]];
        for (start, end) in [
            (EndCondition::Free, EndCondition::Free),
            (fixed([value], &zeros), EndCondition::Free),
            (EndCondition::Free, fixed([value], &zeros)),
            (fixed([value], &zeros), fixed([value], &zeros)),
        ] {
            let c = least_squares_control_points(&k, &t, &rows, start, end).unwrap();
            assert_eq!(c.len(), k.control_point_count());
            assert!(
                c.iter().all(|c| c[0].to_bits() == value.to_bits()),
                "{value}: {c:?}"
            );
        }
    }
}

// ---- refusals ----

const FREE: EndCondition<'static, [f64; 1]> = EndCondition::Free;

/// The error of a fit of one column.
fn refused(
    k: &KnotVector,
    t: &[f64],
    y: &[f64],
    start: EndCondition<'_, [f64; 1]>,
    end: EndCondition<'_, [f64; 1]>,
) -> FitError {
    least_squares_control_points(k, t, &column(y), start, end).unwrap_err()
}

#[test]
fn rows_and_parameters_must_pair_up() {
    let k = knots(1, &[0.0, 0.0, 1.0, 1.0]);
    let t = [0.0, 0.5, 1.0];
    for points in [2, 4] {
        assert_eq!(
            refused(&k, &t, &vec![1.0; points], FREE, FREE),
            FitError::PointCountMismatch {
                parameters: 3,
                points
            }
        );
    }
    assert!(least_squares_control_points(&k, &t, &column(&[1.0; 3]), FREE, FREE).is_ok());
    assert_eq!(
        least_squares_curve(
            k.clone(),
            &t,
            &[Point3::new(0.0, 0.0, 0.0)],
            EndCondition::Free,
            EndCondition::Free
        )
        .unwrap_err(),
        FitError::PointCountMismatch {
            parameters: 3,
            points: 1
        }
    );
    assert_eq!(
        least_squares_curve_2d(
            k,
            &t,
            &[Point2::new(0.0, 0.0)],
            EndCondition::Free,
            EndCondition::Free
        )
        .unwrap_err(),
        FitError::PointCountMismatch {
            parameters: 3,
            points: 1
        }
    );
}

#[test]
fn an_end_takes_at_most_degree_derivatives() {
    for degree in 1..=3 {
        let k = clamped(degree, 0.0, &[1.0, 2.0, 3.0, 4.0], 5.0);
        let t = spread(&k, 40);
        let y = column(&[1.0; 40]);
        let derivatives = vec![[1.0]; degree + 1];
        let most = fixed([1.0], &derivatives[..degree]);
        let over = fixed([1.0], &derivatives);
        assert!(least_squares_control_points(&k, &t, &y, most, FREE).is_ok());
        assert!(least_squares_control_points(&k, &t, &y, FREE, most).is_ok());
        let error = FitError::TooManyDerivatives {
            count: degree + 1,
            max: degree,
        };
        for (start, end) in [(over, FREE), (FREE, over)] {
            assert_eq!(
                least_squares_control_points(&k, &t, &y, start, end).unwrap_err(),
                error
            );
        }
    }
}

#[test]
fn the_ends_fix_at_most_every_control_point() {
    let k = clamped(3, 0.0, &[], 1.0);
    let d = [[1.0]; 3];
    let two = fixed([0.0], &d[..1]);
    let three = fixed([0.0], &d[..2]);
    let four = fixed([0.0], &d);
    let fit = |start, end| least_squares_control_points::<1>(&k, &[], &[], start, end);
    assert!(fit(two, two).is_ok());
    assert!(fit(four, FREE).is_ok());
    assert!(fit(FREE, four).is_ok());
    for (start, end) in [(three, two), (two, three), (four, fixed([0.0], &[]))] {
        assert_eq!(
            fit(start, end).unwrap_err(),
            FitError::TooManyEndConditions { count: 5, max: 4 }
        );
    }
}

#[test]
fn only_the_free_functions_need_data() {
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let end = fixed([0.0], &[]);
    let c = least_squares_control_points(&k, &[0.5], &[[1.0]], end, end).unwrap();
    assert_near(&c, &[0.0, 2.0, 0.0], 1e-14);
    assert_eq!(
        refused(&k, &[0.5], &[1.0], FREE, FREE),
        FitError::SchoenbergWhitney { basis: 1 }
    );
    assert_eq!(
        refused(&k, &[0.0, 2.0], &[1.0; 2], end, end),
        FitError::SchoenbergWhitney { basis: 1 }
    );
    assert_eq!(
        refused(&k, &[], &[], end, end),
        FitError::SchoenbergWhitney { basis: 1 }
    );

    // Degree 2: the last function is zero up to and at the knot 1, and
    // barely not zero just above it, which the rank check then refuses.
    let k = clamped(2, 0.0, &[1.0], 2.0);
    let at = |t| refused(&k, &[0.5, 0.6, t], &[1.0; 3], end, FREE);
    assert_eq!(at(1.0), FitError::SchoenbergWhitney { basis: 3 });
    assert_eq!(
        at(1.0f64.next_down()),
        FitError::SchoenbergWhitney { basis: 3 }
    );
    assert!(matches!(
        at(1.0f64.next_up()),
        FitError::RankDeficient { column: 3, .. }
    ));
}

/// Whether the columns of `a` are independent, by elimination with full
/// pivoting. A pivot of 1e-10 or less counts as zero.
fn full_column_rank(mut a: Vec<Vec<f64>>, columns: usize) -> bool {
    for step in 0..columns {
        let mut best = (0.0, 0, 0);
        for (i, row) in a.iter().enumerate().skip(step) {
            for (j, v) in row.iter().enumerate().skip(step) {
                if v.abs() > best.0 {
                    best = (v.abs(), i, j);
                }
            }
        }
        let (size, i, j) = best;
        if size <= 1e-10 {
            return false;
        }
        a.swap(step, i);
        for row in &mut a {
            row.swap(step, j);
        }
        let pivot = a[step].clone();
        for row in a.iter_mut().skip(step + 1) {
            let factor = row[step] / pivot[step];
            for (v, p) in row.iter_mut().zip(&pivot).skip(step) {
                *v -= factor * p;
            }
        }
    }
    true
}

#[test]
fn the_check_on_free_functions_agrees_with_a_rank_test() {
    // Every subset of a grid of 13 parameters, for every number of control
    // points fixed at each end.
    let grid: Vec<f64> = (0..13).map(|i| f64::from(i) * 0.25).collect();
    let zeros = [[0.0]; 3];
    let end = |count: usize| match count.checked_sub(1) {
        None => FREE,
        Some(derivatives) => fixed([0.0], &zeros[..derivatives]),
    };
    let (mut passes, mut failures) = (0, 0);
    for k in [
        clamped(1, 0.0, &[1.0, 2.0], 3.0),
        clamped(2, 0.0, &[1.0, 1.0, 2.0], 3.0),
    ] {
        let (p, n) = (k.degree(), k.control_point_count());
        let basis: Vec<Vec<f64>> = grid
            .iter()
            .map(|&t| (0..n).map(|j| naive_basis(k.as_slice(), j, p, t)).collect())
            .collect();
        for lo in 0..=p + 1 {
            for fixed_at_end in 0..=(p + 1).min(n - lo) {
                let hi = n - fixed_at_end;
                for mask in 0u32..(1 << grid.len()) {
                    let chosen: Vec<usize> =
                        (0..grid.len()).filter(|i| mask & (1 << i) != 0).collect();
                    let t: Vec<f64> = chosen.iter().map(|&i| grid[i]).collect();
                    let rows = vec![[0.0]; t.len()];
                    let found =
                        least_squares_control_points(&k, &t, &rows, end(lo), end(fixed_at_end));
                    let a = chosen.iter().map(|&i| basis[i][lo..hi].to_vec()).collect();
                    let independent = full_column_rank(a, hi - lo);
                    match found {
                        Ok(_) => passes += 1,
                        Err(FitError::SchoenbergWhitney { basis }) => {
                            assert!((lo..hi).contains(&basis));
                            failures += 1;
                        }
                        Err(other) => panic!("{other:?} for {t:?}"),
                    }
                    assert_eq!(found.is_ok(), independent, "{lo}..{hi}, {t:?}");
                }
            }
        }
    }
    assert!(passes > 1000 && failures > 1000, "{passes} {failures}");
}

#[test]
fn the_rank_check_names_the_control_point_of_the_whole_curve() {
    // Two free columns: the rows at 1 and 1 + d are (1, 0) and (1 - d, d),
    // whose R has the diagonal q, d / q with q^2 = 1 + (1 - d)^2. The ratio
    // is d / 2 to first order, against a least ratio of 1e-12.
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let fit = |d: f64| {
        least_squares_control_points(
            &k,
            &[0.0, 1.0, 1.0 + d],
            &[[0.0], [1.0], [1.0]],
            fixed([0.0], &[]),
            FREE,
        )
    };
    assert!(fit(2.01e-12).is_ok());
    match fit(1.99e-12).unwrap_err() {
        FitError::RankDeficient { ratio, column } => {
            assert_eq!(column, 2);
            assert!((ratio / 0.995e-12 - 1.0).abs() < 1e-3, "{ratio}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn parameters_are_sorted_and_in_the_domain() {
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let y = [1.0, 2.0, 3.0, 4.0];
    let end = fixed([0.0], &[]);
    let ok = |t: &[f64]| least_squares_control_points(&k, t, &column(&y), FREE, FREE).is_ok();
    assert!(ok(&[0.0, 0.5, 1.5, 2.0]));
    assert!(ok(&[0.0, 1.0, 1.0, 2.0]));
    let faults = [
        (
            [0.0f64.next_down(), 0.5, 1.5, 2.0],
            FitError::ParameterOutOfDomain {
                index: 0,
                parameter: 0.0f64.next_down(),
            },
        ),
        (
            [0.0, 0.5, 1.5, 2.0f64.next_up()],
            FitError::ParameterOutOfDomain {
                index: 3,
                parameter: 2.0f64.next_up(),
            },
        ),
        (
            [0.0, 1.5, 1.5f64.next_down(), 2.0],
            FitError::ParametersNotSorted { index: 2 },
        ),
    ];
    for (t, error) in faults {
        assert_eq!(refused(&k, &t, &y, FREE, FREE), error);
        assert_eq!(refused(&k, &t, &y, end, end), error);
        // Also when the ends leave nothing to solve for.
        let all = fixed([0.0], &[[1.0]]);
        assert_eq!(refused(&k, &t, &y, all, end), error);
    }
    assert!(matches!(
        refused(&k, &[0.0, f64::NAN, 1.5, 2.0], &y, FREE, FREE),
        FitError::ParameterOutOfDomain { index: 1, parameter } if parameter.is_nan()
    ));
}

#[test]
fn input_that_is_not_finite_is_named() {
    let k = clamped(3, 0.0, &[1.0, 2.0, 3.0], 4.0);
    let t = spread(&k, 30);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut rows = vec![[1.0, 2.0]; 30];
        rows[17][1] = bad;
        assert_eq!(
            least_squares_control_points(&k, &t, &rows, EndCondition::Free, EndCondition::Free)
                .unwrap_err(),
            FitError::NonFinitePoint { index: 17 }
        );
        let rows = vec![[1.0, 2.0]; 30];
        for order in 0..=2 {
            let mut position = [0.0; 2];
            let mut derivatives = [[0.0; 2]; 2];
            match order {
                0 => position[1] = bad,
                _ => derivatives[order - 1][1] = bad,
            }
            let end = fixed(position, &derivatives);
            assert_eq!(
                least_squares_control_points(&k, &t, &rows, end, EndCondition::Free).unwrap_err(),
                FitError::NonFiniteStart { order }
            );
            assert_eq!(
                least_squares_control_points(&k, &t, &rows, EndCondition::Free, end).unwrap_err(),
                FitError::NonFiniteEnd { order }
            );
        }
    }
}

#[test]
fn values_too_large_to_work_with_are_refused() {
    let line = knots(1, &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(
        refused(&line, &[0.0, 1.0], &[1e308, -1e308], FREE, FREE),
        FitError::Overflow
    );
    // A fixed control point 1e6 * 1e308 away.
    let long = knots(1, &[0.0, 0.0, 1e6, 1e6]);
    for (start, end) in [
        (fixed([0.0], &[[1e308]]), FREE),
        (FREE, fixed([0.0], &[[1e308]])),
    ] {
        assert_eq!(refused(&long, &[], &[], start, end), FitError::Overflow);
    }
    // The Bezier point beside the start is 4.5 y above the ends when the
    // values at thirds are y above and y below them. Here that difference is
    // in range and the control point is not.
    let (o, y) = (1e308, 2e307);
    let cubic = clamped(3, 0.0, &[], 1.0);
    let end = fixed([o], &[]);
    let t = [1.0 / 3.0, 2.0 / 3.0];
    assert_eq!(
        refused(&cubic, &t, &[o + y, o - y], end, end),
        FitError::Overflow
    );
    // A row that bears on fixed control points alone is never worked with.
    let hat = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let end = fixed([-1e308], &[]);
    let rows = column(&[1e308, -1e308, 1e308]);
    let c = least_squares_control_points(&hat, &[0.0, 1.0, 2.0], &rows, end, end).unwrap();
    assert_eq!(c, [[-1e308]; 3]);
    // Basis values over a span this short are not finite. 1 / 1e-307 still is.
    let fit = |h: f64| {
        let rows = column(&[0.0, 1.0, 2.0]);
        let short = knots(1, &[0.0, 0.0, h, 1.0, 1.0]);
        least_squares_control_points(&short, &[0.0, h, 1.0], &rows, FREE, FREE)
    };
    assert_eq!(fit(5e-309), Err(FitError::Overflow));
    assert_eq!(fit(1e-307), Ok(column(&[0.0, 1.0, 2.0])));
    // A control point that stays just inside the range is returned.
    let c =
        least_squares_control_points::<1>(&line, &[], &[], fixed([0.0], &[[1e308]]), FREE).unwrap();
    assert_eq!(c, [[0.0], [1e308]]);
}

#[test]
fn of_two_faults_the_first_in_order_is_reported() {
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let d = [[f64::NAN]; 3];
    let nan = f64::NAN;
    let (two, three) = (fixed([0.0], &d[..2]), fixed([0.0], &d));
    let mismatch = FitError::PointCountMismatch {
        parameters: 0,
        points: 1,
    };
    assert_eq!(refused(&k, &[], &[0.0], two, FREE), mismatch);
    assert_eq!(
        refused(&k, &[], &[], two, three),
        FitError::TooManyDerivatives { count: 2, max: 1 }
    );
    // Too many at one end, and too many control points in all.
    assert_eq!(
        refused(&k, &[], &[], fixed([0.0], &d[..1]), three),
        FitError::TooManyDerivatives { count: 3, max: 1 }
    );
    let one = fixed([0.0], &d[..1]);
    assert_eq!(
        refused(&k, &[1.0], &[nan], one, one),
        FitError::TooManyEndConditions { count: 4, max: 3 }
    );
    let at_nan = fixed([nan], &[]);
    assert_eq!(
        refused(&k, &[1.0], &[nan], at_nan, at_nan),
        FitError::NonFinitePoint { index: 0 }
    );
    assert_eq!(
        refused(&k, &[1.0], &[0.0], at_nan, at_nan),
        FitError::NonFiniteStart { order: 0 }
    );
    // The end's position, then a parameter outside the domain.
    assert_eq!(
        refused(&k, &[3.0], &[0.0], FREE, at_nan),
        FitError::NonFiniteEnd { order: 0 }
    );
    // Function 2 has no data, and a fixed control point overflows.
    let wide = knots(1, &[0.0, 0.0, 5e5, 1e6, 1e6]);
    let huge = [[1e308]];
    assert_eq!(
        refused(&wide, &[0.5], &[0.0], fixed([0.0], &huge), FREE),
        FitError::SchoenbergWhitney { basis: 2 }
    );
    // Overflow, and parameters too close for the rank check.
    assert_eq!(
        refused(
            &k,
            &[0.0, 1.0, 1.0 + 1e-13],
            &[1e308, -1e308, 0.0],
            FREE,
            FREE
        ),
        FitError::Overflow
    );
    assert!(matches!(
        refused(&k, &[0.0, 1.0, 1.0 + 1e-13], &[1.0, -1.0, 0.0], FREE, FREE),
        FitError::RankDeficient { column: 2, .. }
    ));
}

#[test]
fn equal_input_gives_equal_bits() {
    let mut random = Random::new(0x321);
    let k = random_knots(&mut random, 3, 6, false);
    let t = spread(&k, 50);
    let rows: Vec<[f64; 2]> = random_rows(&mut random, 50, 1.0);
    let fit = || {
        least_squares_control_points(&k, &t, &rows, EndCondition::Free, EndCondition::Free).unwrap()
    };
    let (a, b) = (fit(), fit());
    assert_eq!(column_bits(&a, 0), column_bits(&b, 0));
    assert_eq!(column_bits(&a, 1), column_bits(&b, 1));
}

#[test]
fn errors_say_what_is_wrong() {
    for (error, text) in [
        (
            FitError::PointCountMismatch {
                parameters: 3,
                points: 2,
            },
            "3 parameters do not match 2 points",
        ),
        (
            FitError::TooManyDerivatives { count: 4, max: 3 },
            "4 derivatives at one end are too many; at most 3 are allowed",
        ),
        (
            FitError::TooManyEndConditions { count: 5, max: 4 },
            "the two ends fix 5 control points, but there are only 4",
        ),
        (
            FitError::NonFiniteStart { order: 0 },
            "the start position has a coordinate that is not finite",
        ),
        (
            FitError::NonFiniteEnd { order: 2 },
            "end derivative 2 has a coordinate that is not finite",
        ),
        (FitError::Overflow, "a result was not finite"),
        (
            FitError::from(nurbs::NurbsError::Overflow),
            "a result was not finite",
        ),
    ] {
        assert_eq!(error.to_string(), text);
    }
}
