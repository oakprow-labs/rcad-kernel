//! Behavioural tests for curve approximation to a tolerance.
//!
//! The tolerance is met when the largest residual is `<=` it. Expected values
//! were worked in exact rationals, apart from this crate. In every worked case
//! the two largest residuals are at least 0.08 apart, so no choice of knot
//! depends on rounding, except the ties that a test names.

use geometry::{Point2, Point3, Vector2, Vector3};
use nurbs::{MAX_KNOT, NurbsError};
use rcad_fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, RANK_RATIO_MIN, StopReason,
    approximate_control_points, approximate_curve, approximate_curve_2d,
};

fn limits(tolerance: f64, max_interior_knots: usize) -> ApproximationLimits {
    ApproximationLimits {
        tolerance: FitTolerance::new(tolerance).unwrap(),
        max_interior_knots,
    }
}

fn fixed<const K: usize>(position: [f64; K]) -> EndCondition<'static, [f64; K]> {
    EndCondition::Fixed {
        position,
        derivatives: &[],
    }
}

fn free<const K: usize>() -> EndCondition<'static, [f64; K]> {
    EndCondition::Free
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

/// xorshift64*, as elsewhere in the repository.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let x = self.0.wrapping_mul(0x2545_F491_4F6C_DD1D);
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn kink_rows() -> (Vec<f64>, Vec<[f64; 2]>) {
    let t: Vec<f64> = (0..5).map(|i| i as f64 / 4.0).collect();
    let rows = t.iter().map(|&x| [x, (x - 0.5).abs()]).collect();
    (t, rows)
}

fn stopped(e: FitError) -> (StopReason, f64, f64, usize) {
    match e {
        FitError::ToleranceNotMet {
            reason,
            achieved,
            tolerance,
            interior_knots,
        } => (reason, achieved, tolerance, interior_knots),
        other => panic!("expected ToleranceNotMet, got {other:?}"),
    }
}

// ---- 1: one kink, one knot ----

#[test]
fn a_kink_at_a_data_point_takes_one_knot() {
    let (t, rows) = kink_rows();
    let (a, b) = (fixed(rows[0]), fixed(rows[4]));
    // No knots: a line at height 0.5 misses the middle point by 0.5.
    let e = approximate_control_points::<2>(1, &t, &rows, a, b, limits(1e-14, 0)).unwrap_err();
    let (reason, achieved, tolerance, interior) = stopped(e);
    assert_eq!(reason, StopReason::KnotBudget);
    assert!(close(achieved, 0.5, 1e-14));
    assert_eq!(tolerance, 1e-14);
    assert_eq!(interior, 0);
    // One knot, at the worst residual (t = 1/2), is exact.
    let r = approximate_control_points::<2>(1, &t, &rows, a, b, limits(1e-14, 1)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.5, 1.0, 1.0]);
    let want = [[0.0, 0.5], [0.5, 0.0], [1.0, 0.5]];
    for (got, want) in r.control_points.iter().zip(want) {
        assert!(close(got[0], want[0], 1e-14) && close(got[1], want[1], 1e-14));
    }
    // The two fixed ends are the given rows bit for bit.
    assert_eq!(r.control_points[0], rows[0]);
    assert_eq!(r.control_points[2], rows[4]);
    assert!(r.max_residual <= 1e-14);
}

// ---- 2: the tolerance, at, just under and just over ----

#[test]
fn a_residual_exactly_at_the_tolerance_meets_it() {
    // With the ends fixed the line is exact, and the worst residual is
    // exactly 0.5 (all values are dyadic).
    let (t, rows) = kink_rows();
    let (a, b) = (fixed(rows[0]), fixed(rows[4]));
    let at = approximate_control_points::<2>(1, &t, &rows, a, b, limits(0.5, 0)).unwrap();
    assert_eq!(at.knots.as_slice(), &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(at.max_residual, 0.5);
    assert_eq!(at.worst_point, 2);
    let over = approximate_control_points::<2>(1, &t, &rows, a, b, limits(0.5f64.next_up(), 0));
    assert!(over.is_ok());
    let under = approximate_control_points::<2>(1, &t, &rows, a, b, limits(0.5f64.next_down(), 0))
        .unwrap_err();
    let (reason, achieved, tolerance, _) = stopped(under);
    assert_eq!(reason, StopReason::KnotBudget);
    assert_eq!(achieved, 0.5);
    assert_eq!(tolerance, 0.5f64.next_down());
}

// ---- 3: the budget, at and just under what is needed ----

fn two_kink_rows() -> (Vec<f64>, Vec<[f64; 1]>) {
    // Kinks at 1/4 and 3/4: f = 4t up to 1/4, then falling at slope -1 to
    // 3/4 (value 1/2), then rising at slope 2.
    let t: Vec<f64> = (0..9).map(|i| i as f64 / 8.0).collect();
    let f = |x: f64| {
        if x <= 0.25 {
            4.0 * x
        } else if x <= 0.75 {
            1.0 - (x - 0.25)
        } else {
            0.5 + 2.0 * (x - 0.75)
        }
    };
    let rows = t.iter().map(|&x| [f(x)]).collect();
    (t, rows)
}

#[test]
fn the_budget_counts_interior_knots_and_is_inclusive() {
    let (t, rows) = two_kink_rows();
    let (a, b) = (fixed(rows[0]), fixed(rows[8]));
    // One knot (at 1/4) is not enough: the residual left is 0.42.
    let e = approximate_control_points::<1>(1, &t, &rows, a, b, limits(1e-12, 1)).unwrap_err();
    let (reason, achieved, _, interior) = stopped(e);
    assert_eq!(reason, StopReason::KnotBudget);
    assert!(close(achieved, 0.42, 1e-12));
    assert_eq!(interior, 1);
    // Exactly two is enough, and so is more: it stops as soon as it can.
    for budget in [2, 3, 10] {
        let r = approximate_control_points::<1>(1, &t, &rows, a, b, limits(1e-12, budget)).unwrap();
        assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.25, 0.75, 1.0, 1.0]);
        let want = [0.0, 1.0, 0.5, 1.0];
        for (got, want) in r.control_points.iter().zip(want) {
            assert!(close(got[0], want, 1e-13));
        }
    }
    // A budget of 0 on data that is a line needs no knot, and is accepted.
    let line: Vec<[f64; 1]> = t.iter().map(|&x| [2.0 * x]).collect();
    let r = approximate_control_points::<1>(
        1,
        &t,
        &line,
        fixed(line[0]),
        fixed(line[8]),
        limits(1e-12, 0),
    )
    .unwrap();
    assert_eq!(r.knots.len(), 4);
}

// ---- 4: a tolerance out of reach is a stop, and the budget is judged first ----

#[test]
fn rows_that_disagree_stall_once_no_place_is_left_beside_them() {
    // Two rows at t = 1/2, at 1/4 and 3/4, on data y = t elsewhere. The
    // curve can only meet their mean, so 0.25 is the floor. Knots go to 1/2,
    // then by halving to 1/4, 3/4, 3/8 and 5/8. The spans beside 1/2 then
    // hold no other parameter.
    let mut t: Vec<f64> = (0..=8).map(|i| i as f64 / 8.0).collect();
    t.insert(4, 0.5);
    let mut rows: Vec<[f64; 1]> = t.iter().map(|&x| [x]).collect();
    rows[4] = [0.25];
    rows[5] = [0.75];
    let (a, b) = (fixed(rows[0]), fixed(rows[9]));
    for (budget, reason, knots) in [
        (4, StopReason::KnotBudget, 4),
        (5, StopReason::KnotBudget, 5),
        (6, StopReason::Stalled, 5),
        (usize::MAX, StopReason::Stalled, 5),
    ] {
        let e = approximate_control_points::<1>(1, &t, &rows, a, b, limits(1e-3, budget));
        let (why, achieved, _, interior) = stopped(e.unwrap_err());
        assert_eq!((why, interior), (reason, knots));
        assert!(close(achieved, 0.25, 1e-12));
    }
}

#[test]
fn a_row_on_a_knot_takes_the_other_span_if_the_first_has_no_place() {
    // On data y = 0, two rows at one parameter are 1 above and 1 below, so 1 is
    // the floor. The first knot goes to them. The span tried next, the longer
    // one or the first of equal ones, holds no parameter. The other holds one,
    // which takes the second knot, and then no place is left.
    for (t, above) in [
        ([0.0, 1.0, 2.0, 2.0, 5.0], 2),
        ([0.0, 3.0, 3.0, 4.0, 5.0], 1),
        ([0.0, 2.0, 2.0, 3.0, 4.0], 1),
    ] {
        let mut rows = [[0.0]; 5];
        rows[above] = [1.0];
        rows[above + 1] = [-1.0];
        let end = fixed([0.0]);
        let e = approximate_control_points::<1>(1, &t, &rows, end, end, limits(0.5, 5));
        let (why, achieved, _, interior) = stopped(e.unwrap_err());
        assert_eq!((why, interior), (StopReason::Stalled, 2), "{t:?}");
        assert!(close(achieved, 1.0, 1e-14));
    }
}

#[test]
fn a_fixed_end_away_from_its_row_stalls() {
    // The start is held 0.5 above its row, which no knot can change.
    let (t, rows) = kink_rows();
    let a = fixed([0.0, 1.0]);
    let e = approximate_control_points::<2>(1, &t, &rows, a, fixed(rows[4]), limits(0.1, 20));
    let (why, achieved, ..) = stopped(e.unwrap_err());
    assert_eq!((why, achieved), (StopReason::Stalled, 0.5));
}

// ---- 5: a Schoenberg-Whitney failure is a stop, naming the function ----

#[test]
fn a_knot_that_leaves_a_function_without_data_stops_the_fit() {
    // Degree 2, rows at t = 0, 0, 1/2, 1. Three functions fit the three
    // places, leaving 1/4 at t = 0 (the two rows differ). The one knot that
    // could be added, at 1/2, makes four functions on three places: function
    // 2 has nothing of its own.
    let t = [0.0, 0.0, 0.5, 1.0];
    let rows = [[-1.0], [-0.5], [-1.5], [0.0]];
    let e = approximate_control_points::<1>(2, &t, &rows, free(), free(), limits(1e-9, 10))
        .unwrap_err();
    let (reason, achieved, _, interior) = stopped(e);
    assert_eq!(reason, StopReason::SchoenbergWhitney { basis: 2 });
    assert!(close(achieved, 0.25, 1e-14));
    assert_eq!(interior, 0);
}

#[test]
fn a_knot_between_nearly_equal_parameters_stops_the_fit() {
    // Degree 2 on four places, two of them 1e-13 apart and 2 apart in value.
    // One knot makes four functions for four places, so the two close rows
    // are needed and nearly equal.
    let t = [0.0, 0.5, 0.5 + 1e-13, 1.0];
    let rows = [[0.0], [1.0], [-1.0], [0.0]];
    let e = approximate_control_points::<1>(2, &t, &rows, free(), free(), limits(1e-3, 10))
        .unwrap_err();
    let (reason, achieved, _, interior) = stopped(e);
    let StopReason::RankDeficient { ratio, .. } = reason else {
        panic!("{reason:?}");
    };
    assert!(ratio < RANK_RATIO_MIN);
    assert!(close(achieved, 1.0, 1e-9));
    assert_eq!(interior, 0);
}

// ---- 6: ties go to the lowest index ----

#[test]
fn equal_worst_residuals_take_the_first_point() {
    // The line y = 0 misses t = 1/4 and t = 3/4 by exactly 1. A knot at 1/4
    // leaves 0.7193 (control points 0, 16/19, 0); a knot at 3/4 would leave
    // 0.7538. So a tolerance of 0.73 is met only by the first choice.
    let t = [0.0, 0.25, 0.5, 0.75, 0.875, 1.0];
    let rows = [[0.0], [1.0], [0.0], [1.0], [0.0], [0.0]];
    let (a, b) = (fixed(rows[0]), fixed(rows[5]));
    let r = approximate_control_points::<1>(1, &t, &rows, a, b, limits(0.73, 1)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.25, 1.0, 1.0]);
    assert!(close(r.control_points[1][0], 16.0 / 19.0, 1e-14));
    assert!(close(r.max_residual, 0.719_298_245_614_035_1, 1e-13));
    assert_eq!(r.worst_point, 3);
    let e = approximate_control_points::<1>(1, &t, &rows, a, b, limits(0.7, 1)).unwrap_err();
    assert!(close(stopped(e).1, 0.719_298_245_614_035_1, 1e-13));
}

// ---- 7: free ends, and an end derivative ----

#[test]
fn free_ends_fit_a_line_without_knots() {
    let t = [0.0, 0.25, 0.75, 1.0];
    let rows: Vec<[f64; 1]> = t.iter().map(|&x| [2.0 * x + 1.0]).collect();
    let r =
        approximate_control_points::<1>(1, &t, &rows, free(), free(), limits(1e-12, 0)).unwrap();
    assert!(close(r.control_points[0][0], 1.0, 1e-14));
    assert!(close(r.control_points[1][0], 3.0, 1e-14));
}

#[test]
fn a_cubic_with_both_end_slopes_needs_no_knot() {
    // y = t^3 on 9 places: Bezier points 0, 0, 0, 1 with y'(0) = 0, y'(1) = 3.
    let t: Vec<f64> = (0..9).map(|i| i as f64 / 8.0).collect();
    let rows: Vec<[f64; 1]> = t.iter().map(|&x| [x * x * x]).collect();
    let start = EndCondition::Fixed {
        position: [0.0],
        derivatives: &[[0.0]],
    };
    let end = EndCondition::Fixed {
        position: [1.0],
        derivatives: &[[3.0]],
    };
    let r = approximate_control_points::<1>(3, &t, &rows, start, end, limits(1e-12, 0)).unwrap();
    assert_eq!(r.knots.len(), 8);
    for (got, want) in r.control_points.iter().zip([0.0, 0.0, 0.0, 1.0]) {
        assert!(close(got[0], want, 1e-14));
    }
}

#[test]
fn ends_that_need_more_control_points_get_knots_for_them() {
    // y = t^3 with two derivatives at both ends: 6 conditions, and a single
    // cubic span has 4 control points. The two knots are spread evenly over
    // the 7 inner parameters, at 2/8 and 5/8. Each control point is the
    // product of three knots in a row.
    let t: Vec<f64> = (0..9).map(|i| i as f64 / 8.0).collect();
    let rows: Vec<[f64; 1]> = t.iter().map(|&x| [x * x * x]).collect();
    let start = EndCondition::Fixed {
        position: [0.0],
        derivatives: &[[0.0], [0.0]],
    };
    let end = EndCondition::Fixed {
        position: [1.0],
        derivatives: &[[3.0], [6.0]],
    };
    for budget in [2, 3] {
        let r = approximate_control_points::<1>(3, &t, &rows, start, end, limits(1e-12, budget))
            .unwrap();
        assert_eq!(&r.knots.as_slice()[4..6], &[0.25, 0.625]);
        assert_eq!(r.knots.len(), 10);
        let want = [0.0, 0.0, 0.0, 5.0 / 32.0, 5.0 / 8.0, 1.0];
        for (got, want) in r.control_points.iter().zip(want) {
            assert!(close(got[0], want, 1e-14));
        }
    }
    // One knot fewer than needed, by the budget, then by the data.
    for (t, rows, budget) in [
        (&t[..], &rows[..], 1),
        (&[0.0, 0.5, 1.0][..], &rows[..3], 9),
    ] {
        assert_eq!(
            approximate_control_points::<1>(3, t, rows, start, end, limits(1e-12, budget))
                .unwrap_err(),
            FitError::TooManyEndConditions { count: 6, max: 5 }
        );
    }
    // The starting knots count: a stop right after the first fit reports them.
    let mut bumpy = rows.clone();
    bumpy[4][0] += 1.0;
    let e = approximate_control_points::<1>(3, &t, &bumpy, start, end, limits(1e-12, 2));
    let (why, _, _, interior) = stopped(e.unwrap_err());
    assert_eq!((why, interior), (StopReason::KnotBudget, 2));
}

// ---- 8: what is reported is what the curve does ----

#[test]
fn the_reported_residual_is_the_curves_own_distance() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let n = 30;
    let t: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let pts: Vec<Point3> = t
        .iter()
        .map(|&x| Point3::new(x, (3.0 * x).sin() + 0.1 * rng.next(), 0.2 * rng.next()))
        .collect();
    // A tolerance this large is met with no knot, so the residual is that of
    // a single Bezier piece.
    let r = approximate_curve(
        2,
        &t,
        &pts,
        EndCondition::Free,
        EndCondition::Free,
        limits(1e3, 0),
    )
    .unwrap();
    assert!(r.curve.weights().iter().all(|&w| w == 1.0));
    assert_eq!(r.curve.degree(), 2);
    let mut worst = (0.0f64, 0usize);
    for (i, (&ti, p)) in t.iter().zip(&pts).enumerate() {
        let q = r.curve.point_at(ti).unwrap();
        let d = ((q.x - p.x).powi(2) + (q.y - p.y).powi(2) + (q.z - p.z).powi(2)).sqrt();
        if d > worst.0 {
            worst = (d, i);
        }
    }
    assert!(close(r.max_residual, worst.0, 1e-14));
    assert_eq!(r.worst_point, worst.1);
}

// ---- 9: 2D and 3D agree, and so does a repeat ----

#[test]
fn the_plane_gives_the_same_bits_as_space() {
    let n = 40;
    let t: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let xy: Vec<(f64, f64)> = t.iter().map(|&x| (x, (6.0 * x).sin())).collect();
    let p2: Vec<Point2> = xy.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let p3: Vec<Point3> = xy.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect();
    let (s2, e2) = (
        EndCondition::<Point2, Vector2>::Fixed {
            position: p2[0],
            derivatives: &[],
        },
        EndCondition::<Point2, Vector2>::Fixed {
            position: p2[n - 1],
            derivatives: &[],
        },
    );
    let (s3, e3) = (
        EndCondition::<Point3, Vector3>::Fixed {
            position: p3[0],
            derivatives: &[],
        },
        EndCondition::<Point3, Vector3>::Fixed {
            position: p3[n - 1],
            derivatives: &[],
        },
    );
    let a = approximate_curve_2d(3, &t, &p2, s2, e2, limits(1e-4, 30)).unwrap();
    let b = approximate_curve(3, &t, &p3, s3, e3, limits(1e-4, 30)).unwrap();
    assert!(a.curve.knots() == b.curve.knots());
    assert_eq!(a.max_residual, b.max_residual);
    for (p, q) in a
        .curve
        .control_points()
        .iter()
        .zip(b.curve.control_points())
    {
        assert_eq!((p.u, p.v), (q.x, q.y));
        assert_eq!(q.z, 0.0);
    }
    let again = approximate_curve(3, &t, &p3, s3, e3, limits(1e-4, 30)).unwrap();
    assert_eq!(again.curve, b.curve);
}

#[test]
fn curves_pass_on_the_derivatives_of_both_ends() {
    // Two derivatives at the start and one at the end, all different. The
    // fit of the bare rows says what the curves must be.
    let t: Vec<f64> = (0..9).map(|i| i as f64 / 8.0).collect();
    let rows: Vec<[f64; 3]> = t
        .iter()
        .map(|&x| [x, (5.0 * x).sin(), x * x * x - x])
        .collect();
    let flat: Vec<[f64; 2]> = rows.iter().map(|r| [r[0], r[1]]).collect();
    let l = limits(0.2, 4);

    let starts = [[1.0, 5.0, -1.0], [0.5, -2.0, 3.0]];
    let ends = [[2.0, 1.5, 2.5]];
    let want = approximate_control_points::<3>(
        3,
        &t,
        &rows,
        EndCondition::Fixed {
            position: rows[0],
            derivatives: &starts,
        },
        EndCondition::Fixed {
            position: rows[8],
            derivatives: &ends,
        },
        l,
    )
    .unwrap();
    assert!(want.max_residual > 0.0 && want.worst_point > 0);
    let points: Vec<Point3> = rows.iter().map(|r| Point3::new(r[0], r[1], r[2])).collect();
    let vector = |v: [f64; 3]| Vector3::new(v[0], v[1], v[2]);
    let got = approximate_curve(
        3,
        &t,
        &points,
        EndCondition::Fixed {
            position: points[0],
            derivatives: &starts.map(vector),
        },
        EndCondition::Fixed {
            position: points[8],
            derivatives: &ends.map(vector),
        },
        l,
    )
    .unwrap();
    let control: Vec<[f64; 3]> = got
        .curve
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    assert!(got.curve.knots() == &want.knots);
    assert_eq!(control, want.control_points);
    assert_eq!(got.max_residual, want.max_residual);
    assert_eq!(got.worst_point, want.worst_point);

    let starts = starts.map(|v| [v[0], v[1]]);
    let ends = ends.map(|v| [v[0], v[1]]);
    let want = approximate_control_points::<2>(
        3,
        &t,
        &flat,
        EndCondition::Fixed {
            position: flat[0],
            derivatives: &starts,
        },
        EndCondition::Fixed {
            position: flat[8],
            derivatives: &ends,
        },
        l,
    )
    .unwrap();
    assert!(want.max_residual > 0.0 && want.worst_point > 0);
    let points: Vec<Point2> = flat.iter().map(|r| Point2::new(r[0], r[1])).collect();
    let vector = |v: [f64; 2]| Vector2::new(v[0], v[1]);
    let got = approximate_curve_2d(
        3,
        &t,
        &points,
        EndCondition::Fixed {
            position: points[0],
            derivatives: &starts.map(vector),
        },
        EndCondition::Fixed {
            position: points[8],
            derivatives: &ends.map(vector),
        },
        l,
    )
    .unwrap();
    let control: Vec<[f64; 2]> = got
        .curve
        .control_points()
        .iter()
        .map(|p| [p.u, p.v])
        .collect();
    assert!(got.curve.knots() == &want.knots);
    assert_eq!(control, want.control_points);
    assert_eq!(got.max_residual, want.max_residual);
    assert_eq!(got.worst_point, want.worst_point);
}

// ---- 10: the knots it adds ----

#[test]
fn added_knots_are_data_parameters_strictly_inside_and_never_repeated() {
    let n = 50;
    let t: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let rows: Vec<[f64; 1]> = t
        .iter()
        .map(|&x| [(std::f64::consts::TAU * x).sin()])
        .collect();
    // A smooth curve improves with every knot, so each early stop is the
    // budget, and the count it reports is the budget.
    for budget in 0..8 {
        let e = approximate_control_points::<1>(3, &t, &rows, free(), free(), limits(1e-9, budget))
            .unwrap_err();
        let (reason, _, _, interior) = stopped(e);
        assert_eq!(reason, StopReason::KnotBudget);
        assert_eq!(interior, budget);
    }
    let r =
        approximate_control_points::<1>(3, &t, &rows, free(), free(), limits(1e-3, 40)).unwrap();
    let k = r.knots.as_slice();
    let interior = &k[4..k.len() - 4];
    assert!(!interior.is_empty());
    for w in interior.windows(2) {
        assert!(w[0] < w[1]);
    }
    for &x in interior {
        assert!(0.0 < x && x < 1.0 && t.contains(&x));
    }
    assert!(r.max_residual <= 1e-3);
}

fn samples(n: usize, f: impl Fn(f64) -> f64) -> (Vec<f64>, Vec<[f64; 1]>) {
    let t: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let rows = t.iter().map(|&x| [f(x)]).collect();
    (t, rows)
}

#[test]
fn a_smooth_curve_takes_few_knots() {
    // The worst row of a fit with free ends is usually an end. If knots were
    // put as near to it as they can be, they would pile up there.
    let (t, rows) = samples(401, |x| (std::f64::consts::TAU * x).sin());
    for (tolerance, most) in [(1e-2, 6), (1e-4, 20)] {
        let r =
            approximate_control_points::<1>(3, &t, &rows, free(), free(), limits(tolerance, most));
        assert!(r.unwrap().max_residual <= tolerance);
    }
}

#[test]
fn many_equal_features_are_followed_one_by_one() {
    // The largest residual hardly falls until every feature has its knots,
    // so a fit that gave up after a few knots without progress would fail.
    let wave = samples(401, |x| (10.0 * std::f64::consts::TAU * x).sin());
    let bumps = samples(401, |x| {
        (0..8)
            .map(|j| (-(60.0 * x - 7.5 * (j as f64 + 0.5)).powi(2)).exp())
            .sum()
    });
    for (t, rows) in [wave, bumps] {
        let r = approximate_control_points::<1>(3, &t, &rows, free(), free(), limits(1e-2, 80));
        assert!(r.unwrap().max_residual <= 1e-2);
    }
}

#[test]
fn a_knot_goes_to_the_worst_row_unless_it_is_in_the_outer_quarter() {
    // Values 0, 1, 0, 0 with the 1 at `q`. A knot at q = 1/4 leaves 6/13 and
    // a knot at 1/2 leaves 4/5, so 0.9 is met by one knot either way.
    let rows = [[0.0], [1.0], [0.0], [0.0]];
    let mirrored = [[0.0], [0.0], [1.0], [0.0]];
    let knot = |t: &[f64], rows: &[[f64; 1]]| {
        let r =
            approximate_control_points::<1>(1, t, rows, fixed([0.0]), fixed([0.0]), limits(0.9, 1));
        r.unwrap().knots.as_slice()[2]
    };
    let q = 0.25f64;
    assert_eq!(knot(&[0.0, q, 0.5, 1.0], &rows), q);
    assert_eq!(knot(&[0.0, q.next_up(), 0.5, 1.0], &rows), q.next_up());
    assert_eq!(knot(&[0.0, q.next_down(), 0.5, 1.0], &rows), 0.5);
    let q = 0.75f64;
    assert_eq!(knot(&[0.0, 0.5, q, 1.0], &mirrored), q);
    assert_eq!(
        knot(&[0.0, 0.5, q.next_down(), 1.0], &mirrored),
        q.next_down()
    );
    assert_eq!(knot(&[0.0, 0.5, q.next_up(), 1.0], &mirrored), 0.5);
}

#[test]
fn the_fit_stays_near_the_source_between_dense_points() {
    // Half a unit circle at 101 angles, to a tolerance of 1e-5. Between the
    // data the curve is checked against the circle itself.
    let angle = |i: f64| std::f64::consts::PI * i / 100.0;
    let t: Vec<f64> = (0..=100).map(|i| angle(i as f64)).collect();
    let points: Vec<Point2> = t.iter().map(|a| Point2::new(a.cos(), a.sin())).collect();
    let r = approximate_curve_2d(
        3,
        &t,
        &points,
        EndCondition::Free,
        EndCondition::Free,
        limits(1e-5, 20),
    )
    .unwrap();
    let mut worst = 0.0f64;
    for i in 0..2000 {
        let a = angle(i as f64 / 20.0);
        let p = r.curve.point_at(a).unwrap();
        worst = worst.max((p.u - a.cos()).hypot(p.v - a.sin()));
    }
    assert!(worst <= 1.1e-5, "{worst}");
    assert!(worst >= r.max_residual - 1e-15);
}

// ---- 11: arguments, in the order they are checked ----

#[test]
fn arguments_are_checked_in_order() {
    let t = [0.0, 0.5, 1.0];
    let rows = [[0.0], [1.0], [0.0]];
    let l = limits(1e-9, 5);
    let run = |degree: usize, t: &[f64], rows: &[[f64; 1]]| {
        approximate_control_points::<1>(degree, t, rows, free(), free(), l).unwrap_err()
    };
    // 1. The degree, ahead of the count.
    for degree in [0, 26] {
        assert_eq!(
            run(degree, &t, &rows[..2]),
            FitError::Nurbs(NurbsError::InvalidDegree { degree })
        );
    }
    // 2. The count, ahead of everything about the values.
    assert_eq!(
        run(1, &[f64::NAN, 0.5, 1.0], &rows[..2]),
        FitError::PointCountMismatch {
            parameters: 3,
            points: 2
        }
    );
    // 3. At least two rows.
    assert_eq!(
        run(1, &[0.5], &rows[..1]),
        FitError::TooFewPoints { count: 1 }
    );
    // 4. The first faulty parameter, NaN or decreasing.
    assert_eq!(
        run(1, &[0.0, f64::NAN, 0.5], &rows),
        FitError::NonFiniteParameter { index: 1 }
    );
    assert_eq!(
        run(1, &[0.0, 1.0, 0.5], &rows),
        FitError::ParametersNotSorted { index: 2 }
    );
    assert_eq!(
        run(1, &[0.0, 0.7, f64::INFINITY], &rows),
        FitError::NonFiniteParameter { index: 2 }
    );
    // 5. No domain.
    assert_eq!(
        run(1, &[0.5, 0.5, 0.5], &rows),
        FitError::EmptyDomain { parameter: 0.5 }
    );
    // 6. A knot beyond MAX_KNOT: exactly at it is accepted.
    let at_max =
        approximate_control_points::<1>(1, &[0.0, 0.5, MAX_KNOT], &rows, free(), free(), l);
    assert!(at_max.is_ok());
    assert!(matches!(
        run(1, &[0.0, 0.5, MAX_KNOT.next_up()], &rows),
        FitError::Nurbs(NurbsError::KnotOutOfRange { .. })
    ));
    // 7. The least-squares errors pass through unchanged, in their order:
    // derivatives, then non-finite rows.
    let two = EndCondition::Fixed {
        position: [0.0],
        derivatives: &[[1.0], [1.0]],
    };
    let bad = [[0.0], [f64::NAN], [0.0]];
    assert_eq!(
        approximate_control_points::<1>(1, &t, &bad, two, free(), l).unwrap_err(),
        FitError::TooManyDerivatives { count: 2, max: 1 }
    );
    assert_eq!(
        approximate_control_points::<1>(1, &t, &bad, free(), free(), l).unwrap_err(),
        FitError::NonFinitePoint { index: 1 }
    );
    // Then what the fit itself cannot hold.
    let huge = [[f64::MAX], [-f64::MAX], [0.0]];
    assert_eq!(run(1, &t, &huge), FitError::Overflow);
}

#[test]
fn knots_then_derivatives_then_end_conditions_are_checked() {
    // Five derivatives at degree 1 are too many, and with no knot allowed
    // they are too many conditions as well.
    let rows = [[0.0], [1.0], [0.0]];
    let held = |derivatives: &'static [[f64; 1]]| EndCondition::Fixed {
        position: [0.0],
        derivatives,
    };
    let (one, two, five) = (held(&[[1.0]]), held(&[[1.0]; 2]), held(&[[1.0]; 5]));
    let run = |last: f64, start, end| {
        approximate_control_points::<1>(1, &[0.0, 0.5, last], &rows, start, end, limits(1e-9, 0))
            .unwrap_err()
    };
    assert!(matches!(
        run(MAX_KNOT.next_up(), five, free()),
        FitError::Nurbs(NurbsError::KnotOutOfRange { .. })
    ));
    // At the largest knot the derivatives are next, the start's first.
    for (start, end, count) in [(five, two, 5), (two, five, 2), (one, five, 5)] {
        assert_eq!(
            run(MAX_KNOT, start, end),
            FitError::TooManyDerivatives { count, max: 1 }
        );
    }
    // As many derivatives as the degree pass. With a free end they leave the
    // line of slope 1, which is MAX_KNOT above the last row.
    assert_eq!(
        run(MAX_KNOT, one, free()),
        FitError::ToleranceNotMet {
            reason: StopReason::KnotBudget,
            achieved: MAX_KNOT,
            tolerance: 1e-9,
            interior_knots: 0
        }
    );
    assert_eq!(
        run(MAX_KNOT, one, fixed([0.0])),
        FitError::TooManyEndConditions { count: 3, max: 2 }
    );
}
