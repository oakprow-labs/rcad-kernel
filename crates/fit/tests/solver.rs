//! Behavioural tests for `BandedLeastSquares`: exact solutions, an
//! independent least-squares oracle, the band's shape, and the rank check at,
//! just under and just over `RANK_RATIO_MIN` on matrices whose singular
//! values are known.
//!
//! The rank check refuses a ratio strictly below `RANK_RATIO_MIN` (`<`); a
//! ratio exactly at it is accepted.

use rcad_fit::{BandedLeastSquares, FitError, RANK_RATIO_MIN};

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + b.abs())
}

// ---- exact solutions ----

#[test]
fn identity_gives_the_right_hand_side_back() {
    let mut ls = BandedLeastSquares::<1>::new(4, 1).unwrap();
    for (j, v) in [3.0, -1.5, 0.25, 7.0].into_iter().enumerate() {
        ls.add_row(j, &[1.0], [v]).unwrap();
    }
    let s = ls.solve().unwrap();
    assert_eq!(s.coefficients, vec![[3.0], [-1.5], [0.25], [7.0]]);
    assert_eq!(s.rank_ratio, 1.0);
}

#[test]
fn a_square_tridiagonal_system_has_its_exact_solution() {
    // Rows of (1, 4, 1), the shape of a cubic interpolation system, with
    // x = (1, 2, ..., 6). Bandwidth 3: each row starts one column before its
    // diagonal, except the first.
    let n = 6;
    let x: Vec<f64> = (1..=n).map(|i| i as f64).collect();
    let mut ls = BandedLeastSquares::<1>::new(n, 3).unwrap();
    ls.add_row(0, &[4.0, 1.0], [4.0 * x[0] + x[1]]).unwrap();
    for i in 1..n - 1 {
        ls.add_row(i - 1, &[1.0, 4.0, 1.0], [x[i - 1] + 4.0 * x[i] + x[i + 1]])
            .unwrap();
    }
    ls.add_row(n - 2, &[1.0, 4.0], [x[n - 2] + 4.0 * x[n - 1]])
        .unwrap();
    let s = ls.solve().unwrap();
    for (j, c) in s.coefficients.iter().enumerate() {
        assert!(close(c[0], x[j], 1e-14), "column {j}: {}", c[0]);
    }
}

#[test]
fn an_overdetermined_consistent_system_is_solved_exactly_for_each_coordinate() {
    // 30 rows over 8 columns with bandwidth 3, right-hand sides made from a
    // known solution in three coordinates.
    let n = 8;
    let truth: Vec<[f64; 3]> = (0..n)
        .map(|j| {
            let j = j as f64;
            [j * j - 3.0, 2.0 * j + 1.0, (j * 0.7).sin()]
        })
        .collect();
    let mut ls = BandedLeastSquares::<3>::new(n, 3).unwrap();
    for r in 0..30 {
        let first = (r * (n - 2)) / 30;
        let a = 1.0 + (r % 3) as f64;
        let row = [a, 0.5 + (r % 5) as f64, 2.0 - (r % 2) as f64];
        let mut rhs = [0.0; 3];
        for (d, out) in rhs.iter_mut().enumerate() {
            *out = (0..3).map(|t| row[t] * truth[first + t][d]).sum();
        }
        ls.add_row(first, &row, rhs).unwrap();
    }
    let s = ls.solve().unwrap();
    for (j, c) in s.coefficients.iter().enumerate() {
        for d in 0..3 {
            assert!(
                close(c[d], truth[j][d], 1e-13),
                "column {j}, coordinate {d}"
            );
        }
    }
}

#[test]
fn a_straight_line_fit_matches_the_closed_form_regression() {
    // Least squares y ~ a + b x on inconsistent data. The oracle is the
    // textbook formula b = Sxy / Sxx, a = mean(y) - b mean(x), which shares
    // nothing with QR.
    let xs: Vec<f64> = (0..11).map(|i| i as f64 * 0.3).collect();
    let ys: Vec<f64> = xs
        .iter()
        .enumerate()
        .map(|(i, x)| 2.0 - 0.75 * x + if i % 2 == 0 { 0.1 } else { -0.13 })
        .collect();
    let mut ls = BandedLeastSquares::<1>::new(2, 2).unwrap();
    for (x, y) in xs.iter().zip(&ys) {
        ls.add_row(0, &[1.0, *x], [*y]).unwrap();
    }
    let s = ls.solve().unwrap();
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxy: f64 = xs.iter().zip(&ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let b = sxy / sxx;
    let a = my - b * mx;
    assert!(close(s.coefficients[0][0], a, 1e-14));
    assert!(close(s.coefficients[1][0], b, 1e-14));
}

// ---- the band ----

/// The overdetermined system above, with a given bandwidth for the solver.
fn banded_system(bandwidth: usize) -> BandedLeastSquares<1> {
    let n = 7;
    let mut ls = BandedLeastSquares::<1>::new(n, bandwidth).unwrap();
    for r in 0..25 {
        let first = (r * (n - 2)) / 25;
        let row = [1.0 + (r % 4) as f64, -0.5 + (r % 3) as f64, 1.5];
        ls.add_row(first, &row, [(r as f64 * 0.37).cos()]).unwrap();
    }
    ls
}

#[test]
fn a_wider_band_gives_the_same_answer() {
    // The rows fit a band of 3; storing them in a band as wide as the
    // matrix must not change the solution beyond rounding.
    let narrow = banded_system(3).solve().unwrap();
    let wide = banded_system(7).solve().unwrap();
    for (a, b) in narrow.coefficients.iter().zip(&wide.coefficients) {
        assert!(close(a[0], b[0], 1e-13), "{} vs {}", a[0], b[0]);
    }
}

#[test]
fn shape_must_be_positive() {
    assert!(matches!(
        BandedLeastSquares::<1>::new(0, 1),
        Err(FitError::InvalidShape {
            columns: 0,
            bandwidth: 1
        })
    ));
    assert!(matches!(
        BandedLeastSquares::<1>::new(3, 0),
        Err(FitError::InvalidShape {
            columns: 3,
            bandwidth: 0
        })
    ));
    assert!(BandedLeastSquares::<1>::new(1, 1).is_ok());
}

#[test]
fn a_row_wider_than_the_band_or_empty_is_refused() {
    let mut ls = BandedLeastSquares::<1>::new(5, 2).unwrap();
    // Exactly the bandwidth is fine; one more is not.
    ls.add_row(0, &[1.0, 2.0], [0.0]).unwrap();
    assert!(matches!(
        ls.add_row(0, &[1.0, 2.0, 3.0], [0.0]),
        Err(FitError::InvalidRowWidth {
            row: 1,
            width: 3,
            bandwidth: 2
        })
    ));
    assert!(matches!(
        ls.add_row(0, &[], [0.0]),
        Err(FitError::InvalidRowWidth {
            row: 1,
            width: 0,
            bandwidth: 2
        })
    ));
    assert_eq!(ls.rows(), 1);
}

#[test]
fn a_row_past_the_last_column_is_refused() {
    let mut ls = BandedLeastSquares::<1>::new(5, 2).unwrap();
    // Ends exactly at the last column: fine.
    ls.add_row(3, &[1.0, 2.0], [0.0]).unwrap();
    assert!(matches!(
        ls.add_row(4, &[1.0, 2.0], [0.0]),
        Err(FitError::RowOutOfBounds {
            row: 1,
            first: 4,
            width: 2,
            columns: 5
        })
    ));
    assert!(matches!(
        ls.add_row(usize::MAX, &[1.0], [0.0]),
        Err(FitError::RowOutOfBounds { row: 1, .. })
    ));
}

#[test]
fn rows_must_come_in_order_of_their_first_column() {
    let mut ls = BandedLeastSquares::<1>::new(5, 2).unwrap();
    ls.add_row(2, &[1.0, 1.0], [0.0]).unwrap();
    // The same first column again is fine.
    ls.add_row(2, &[1.0, -1.0], [0.0]).unwrap();
    assert!(matches!(
        ls.add_row(1, &[1.0, 1.0], [0.0]),
        Err(FitError::RowsOutOfOrder {
            row: 2,
            first: 1,
            previous: 2
        })
    ));
    assert_eq!(ls.rows(), 2);
}

#[test]
fn non_finite_rows_are_refused_and_leave_the_system_unchanged() {
    let mut ls = BandedLeastSquares::<2>::new(2, 2).unwrap();
    ls.add_row(0, &[1.0, 0.0], [1.0, 2.0]).unwrap();
    for bad in [f64::NAN, f64::INFINITY] {
        assert!(matches!(
            ls.add_row(0, &[1.0, bad], [0.0, 0.0]),
            Err(FitError::NonFiniteRow { row: 1 })
        ));
        assert!(matches!(
            ls.add_row(0, &[1.0, 1.0], [0.0, bad]),
            Err(FitError::NonFiniteRow { row: 1 })
        ));
    }
    ls.add_row(1, &[1.0], [3.0, 4.0]).unwrap();
    let s = ls.solve().unwrap();
    assert_eq!(s.coefficients, vec![[1.0, 2.0], [3.0, 4.0]]);
}

#[test]
fn solving_twice_or_after_more_rows_works() {
    let mut ls = BandedLeastSquares::<1>::new(2, 2).unwrap();
    ls.add_row(0, &[1.0, 0.0], [1.0]).unwrap();
    ls.add_row(1, &[1.0], [2.0]).unwrap();
    let first = ls.solve().unwrap();
    assert_eq!(first, ls.solve().unwrap());
    // A third row that disagrees pulls column 1 to the mean.
    ls.add_row(1, &[1.0], [4.0]).unwrap();
    let s = ls.solve().unwrap();
    assert!(close(s.coefficients[1][0], 3.0, 1e-15));
}

// ---- rank check: min |R_ii| / max |R_ii| < 1e-12 is an error ----

#[test]
fn the_threshold_is_one_in_ten_to_the_twelve() {
    assert_eq!(RANK_RATIO_MIN, 1e-12);
}

/// A diagonal matrix: its singular values are its entries, and so is R, so
/// the ratio is computed exactly.
fn diagonal(values: &[f64]) -> BandedLeastSquares<1> {
    let mut ls = BandedLeastSquares::<1>::new(values.len(), 1).unwrap();
    for (j, &v) in values.iter().enumerate() {
        ls.add_row(j, &[v], [v]).unwrap();
    }
    ls
}

#[test]
fn ratio_exactly_at_the_threshold_is_accepted() {
    let s = diagonal(&[1.0, RANK_RATIO_MIN, 0.5]).solve().unwrap();
    assert_eq!(s.rank_ratio, RANK_RATIO_MIN);
    for c in &s.coefficients {
        assert_eq!(c[0], 1.0);
    }
}

#[test]
fn ratio_just_over_the_threshold_is_accepted() {
    let s = diagonal(&[1.0, RANK_RATIO_MIN.next_up()]).solve().unwrap();
    assert_eq!(s.rank_ratio, RANK_RATIO_MIN.next_up());
}

#[test]
fn ratio_just_under_the_threshold_is_refused_naming_the_column() {
    let under = RANK_RATIO_MIN.next_down();
    match diagonal(&[1.0, 0.5, under]).solve() {
        Err(FitError::RankDeficient { ratio, column }) => {
            assert_eq!(ratio, under);
            assert_eq!(column, 2);
        }
        other => panic!("unexpected {other:?}"),
    }
}

#[test]
fn the_ratio_does_not_depend_on_scale() {
    // Scaled by powers of two, so the entries and the ratio stay exact.
    for scale in [2f64.powi(-40), 2f64.powi(40)] {
        let s = diagonal(&[scale, scale * RANK_RATIO_MIN]).solve().unwrap();
        assert_eq!(s.rank_ratio, RANK_RATIO_MIN);
        assert!(matches!(
            diagonal(&[scale, scale * RANK_RATIO_MIN.next_down()]).solve(),
            Err(FitError::RankDeficient { column: 1, .. })
        ));
    }
}

/// `A = Q S`, where `Q` rotates each pair of rows (2k, 2k+1) by its own
/// angle and `S` is diagonal: `A` has singular values `s` exactly, and its
/// rows fall in a band of 2. R is `S` up to signs and rounding.
fn rotated(s: &[f64], rhs_truth: &[f64]) -> BandedLeastSquares<1> {
    assert_eq!(s.len() % 2, 0);
    let mut ls = BandedLeastSquares::<1>::new(s.len(), 2).unwrap();
    for k in 0..s.len() / 2 {
        let angle = 0.3 + 0.4 * k as f64;
        let (sn, cs) = angle.sin_cos();
        let (j, a, b) = (2 * k, s[2 * k], s[2 * k + 1]);
        let rows = [[cs * a, -sn * b], [sn * a, cs * b]];
        for row in rows {
            let rhs = row[0] * rhs_truth[j] + row[1] * rhs_truth[j + 1];
            ls.add_row(j, &row, [rhs]).unwrap();
        }
    }
    ls
}

#[test]
fn rank_check_on_rotated_matrices_with_known_singular_values() {
    let x = [1.0, -2.0, 0.5, 3.0, -1.0, 2.5];
    // Ratio of smallest to largest singular value just over and just under
    // the threshold, by a relative 1e-6, well above R's rounding (about
    // 1e-15 relative).
    let over = RANK_RATIO_MIN * (1.0 + 1e-6);
    let under = RANK_RATIO_MIN * (1.0 - 1e-6);
    let s = rotated(&[1.0, 0.5, 0.25, over, 0.75, 0.125], &x)
        .solve()
        .unwrap();
    assert!(close(s.rank_ratio, over, 1e-12), "{}", s.rank_ratio);
    match rotated(&[1.0, 0.5, 0.25, under, 0.75, 0.125], &x).solve() {
        Err(FitError::RankDeficient { ratio, column }) => {
            assert!(close(ratio, under, 1e-12), "{ratio}");
            assert_eq!(column, 3);
        }
        other => panic!("unexpected {other:?}"),
    }
}

#[test]
fn a_column_with_no_data_is_rank_deficient() {
    let mut ls = BandedLeastSquares::<1>::new(3, 1).unwrap();
    ls.add_row(0, &[1.0], [1.0]).unwrap();
    ls.add_row(2, &[1.0], [1.0]).unwrap();
    match ls.solve() {
        Err(FitError::RankDeficient { ratio, column }) => {
            assert_eq!(ratio, 0.0);
            assert_eq!(column, 1);
        }
        other => panic!("unexpected {other:?}"),
    }
}

#[test]
fn fewer_rows_than_columns_is_rank_deficient() {
    let mut ls = BandedLeastSquares::<1>::new(3, 3).unwrap();
    ls.add_row(0, &[1.0, 2.0, 3.0], [1.0]).unwrap();
    ls.add_row(0, &[0.0, 1.0, 1.0], [1.0]).unwrap();
    assert!(matches!(
        ls.solve(),
        Err(FitError::RankDeficient { column: 2, .. })
    ));
    let empty = BandedLeastSquares::<1>::new(2, 1).unwrap();
    assert!(matches!(
        empty.solve(),
        Err(FitError::RankDeficient { ratio, .. }) if ratio == 0.0
    ));
}

#[test]
fn equal_columns_are_rank_deficient() {
    // Two identical columns: singular, though no column is empty.
    let mut ls = BandedLeastSquares::<1>::new(2, 2).unwrap();
    for r in 0..5 {
        let v = 1.0 + r as f64 * 0.1;
        ls.add_row(0, &[v, v], [1.0]).unwrap();
    }
    assert!(matches!(
        ls.solve(),
        Err(FitError::RankDeficient { column: 1, .. })
    ));
}

// ---- accuracy on nearly singular data ----

#[test]
fn nearly_singular_systems_lose_accuracy_only_in_proportion_to_the_condition() {
    // Condition 1e8: QR's error grows like cond * eps, about 1e-8, where
    // normal equations would square it to about 1. The bound below allows
    // a factor of 100 over cond * eps.
    let x = [1.0, -2.0, 0.5, 3.0];
    let s = rotated(&[1.0, 1e-8, 0.5, 0.25], &x).solve().unwrap();
    let worst = s
        .coefficients
        .iter()
        .zip(&x)
        .map(|(c, t)| (c[0] - t).abs() / t.abs())
        .fold(0.0, f64::max);
    assert!(worst < 100.0 * 1e8 * f64::EPSILON, "relative error {worst}");
}

#[test]
fn nearly_singular_rows_of_rotated_columns_are_solved_accurately() {
    // A = S V^T: each pair of rows is a rotation of two columns, scaled by
    // 1 and 1e-8. A^T A = V S^2 V^T has condition 1e16, so normal equations
    // lose all accuracy here (measured: 20% error); QR's error stays within
    // cond * eps.
    let x = [1.0, -2.0, 0.5, 3.0];
    let s = [1.0, 1e-8, 0.5, 0.25];
    let mut ls = BandedLeastSquares::<1>::new(4, 2).unwrap();
    for k in 0..2 {
        let (sn, cs) = (0.3 + 0.4 * k as f64).sin_cos();
        let j = 2 * k;
        for row in [[cs * s[j], -sn * s[j]], [sn * s[j + 1], cs * s[j + 1]]] {
            ls.add_row(j, &row, [row[0] * x[j] + row[1] * x[j + 1]])
                .unwrap();
        }
    }
    let sol = ls.solve().unwrap();
    for (c, t) in sol.coefficients.iter().zip(&x) {
        let err = (c[0] - t).abs() / t.abs();
        assert!(err < 1e8 * f64::EPSILON, "relative error {err}");
    }
}
