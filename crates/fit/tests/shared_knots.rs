//! Behavioural tests for several curves approximated on one set of knots.
//!
//! One knot is added at a time, for the worst residual over all curves; ties
//! go to the lower curve, then the lower point. Expected values were worked in
//! exact rationals, apart from this crate.

use geometry::{Point2, Point3, Vector2, Vector3};
use rcad_fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, PointSet2, PointSet3, RowSet,
    StopReason, approximate_control_points, approximate_curves_shared,
    approximate_curves_shared_2d, approximate_shared_control_points,
};

fn limits(tolerance: f64, max_interior_knots: usize) -> ApproximationLimits {
    ApproximationLimits {
        tolerance: FitTolerance::new(tolerance).unwrap(),
        max_interior_knots,
    }
}

fn fixed1(v: f64) -> EndCondition<'static, [f64; 1]> {
    EndCondition::Fixed {
        position: [v],
        derivatives: &[],
    }
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn t9() -> Vec<f64> {
    (0..9).map(|i| i as f64 / 8.0).collect()
}

/// Rises from 0 to 1 at 1/4, then falls to 0 at 1 (kink at 1/4).
fn curve_a(x: f64) -> f64 {
    if x <= 0.25 {
        4.0 * x
    } else {
        1.0 - 4.0 / 3.0 * (x - 0.25)
    }
}

/// The mirror of `curve_a`: its kink is at 3/4.
fn curve_b(x: f64) -> f64 {
    1.0 - curve_a(1.0 - x)
}

fn rows_of(t: &[f64], f: impl Fn(f64) -> f64) -> Vec<[f64; 1]> {
    t.iter().map(|&x| [f(x)]).collect()
}

fn stopped(e: FitError) -> (StopReason, f64, usize) {
    match e {
        FitError::ToleranceNotMet {
            reason,
            achieved,
            interior_knots,
            ..
        } => (reason, achieved, interior_knots),
        other => panic!("expected ToleranceNotMet, got {other:?}"),
    }
}

// ---- 1: each curve's kink lands in the shared knots ----

#[test]
fn two_kinks_on_two_curves_need_two_shared_knots() {
    let t = t9();
    let (ra, rb) = (rows_of(&t, curve_a), rows_of(&t, curve_b));
    let sets = [
        RowSet {
            parameters: &t,
            rows: &ra,
            start: fixed1(ra[0][0]),
            end: fixed1(ra[8][0]),
        },
        RowSet {
            parameters: &t,
            rows: &rb,
            start: fixed1(rb[0][0]),
            end: fixed1(rb[8][0]),
        },
    ];
    // Alone, each needs one knot, at different places.
    for (rows, kink) in [(&ra, 0.25), (&rb, 0.75)] {
        let one = approximate_control_points::<1>(
            1,
            &t,
            rows,
            fixed1(rows[0][0]),
            fixed1(rows[8][0]),
            limits(1e-12, 1),
        )
        .unwrap();
        assert_eq!(one.knots.as_slice()[2], kink);
    }
    // Together, one knot leaves 56/75 = 0.7467 on the second curve.
    let e = approximate_shared_control_points::<1>(1, &sets, limits(1e-12, 1)).unwrap_err();
    let (reason, achieved, interior) = stopped(e);
    assert_eq!(reason, StopReason::KnotBudget);
    assert!(close(achieved, 56.0 / 75.0, 1e-12));
    assert_eq!(interior, 1);
    // Two is enough, and the knots are the union.
    let r = approximate_shared_control_points::<1>(1, &sets, limits(1e-12, 2)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.25, 0.75, 1.0, 1.0]);
    assert_eq!(r.control_points.len(), 2);
    assert!(r.max_residual <= 1e-12);
}

// ---- 2: ties, then the worst place in another curve ----

#[test]
fn the_first_curve_wins_a_tie() {
    // Both curves start 1 away from their end line, at 1/4 and 3/4: a tie of
    // exactly 1. A knot at 1/4 leaves 0.7467 and a knot at 3/4 would leave
    // the same on the other curve, so a tolerance of 0.75 is met by either;
    // which one it was shows in the knots.
    let t = t9();
    let (ra, rb) = (rows_of(&t, curve_a), rows_of(&t, curve_b));
    let sets = [
        RowSet {
            parameters: &t,
            rows: &ra,
            start: fixed1(0.0),
            end: fixed1(0.0),
        },
        RowSet {
            parameters: &t,
            rows: &rb,
            start: fixed1(1.0),
            end: fixed1(1.0),
        },
    ];
    let r = approximate_shared_control_points::<1>(1, &sets, limits(0.75, 1)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.25, 1.0, 1.0]);
    assert_eq!(r.worst, (1, 6));
    // Swapped, the first set is now the one with the kink at 3/4.
    let swapped = [sets[1], sets[0]];
    let r = approximate_shared_control_points::<1>(1, &swapped, limits(0.75, 1)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.75, 1.0, 1.0]);
}

// ---- 3: curves with their own parameters and counts ----

#[test]
fn curves_may_have_different_parameters_and_counts() {
    let t = t9();
    // The second curve is |t - 1/2| at five places; kinks at 1/4 and 3/4 are
    // curve one's.
    let t5: Vec<f64> = (0..5).map(|i| i as f64 / 4.0).collect();
    let rg = rows_of(&t5, |x| (x - 0.5).abs());
    let ra = rows_of(&t, |x| {
        if x <= 0.25 {
            4.0 * x
        } else if x <= 0.75 {
            1.0 - (x - 0.25)
        } else {
            0.5 + 2.0 * (x - 0.75)
        }
    });
    let sets = [
        RowSet {
            parameters: &t,
            rows: &ra,
            start: fixed1(0.0),
            end: fixed1(1.0),
        },
        RowSet {
            parameters: &t5,
            rows: &rg,
            start: fixed1(0.5),
            end: fixed1(0.5),
        },
    ];
    let e = approximate_shared_control_points::<1>(1, &sets, limits(1e-12, 2)).unwrap_err();
    let (reason, achieved, interior) = stopped(e);
    assert_eq!(reason, StopReason::KnotBudget);
    assert!(close(achieved, 1.0 / 6.0, 1e-12));
    assert_eq!(interior, 2);
    let r = approximate_shared_control_points::<1>(1, &sets, limits(1e-12, 3)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]);
    let a = [0.0, 1.0, 0.75, 0.5, 1.0];
    let g = [0.5, 0.25, 0.0, 0.25, 0.5];
    for (got, want) in r.control_points[0].iter().zip(a) {
        assert!(close(got[0], want, 1e-13));
    }
    for (got, want) in r.control_points[1].iter().zip(g) {
        assert!(close(got[0], want, 1e-13));
    }
}

// ---- 4: one curve is the single case, to the bit ----

#[test]
fn a_single_set_equals_the_single_curve_function() {
    let t = t9();
    let ra = rows_of(&t, curve_a);
    let one =
        approximate_control_points::<1>(1, &t, &ra, fixed1(0.0), fixed1(0.0), limits(1e-12, 4))
            .unwrap();
    let sets = [RowSet {
        parameters: &t,
        rows: &ra,
        start: fixed1(0.0),
        end: fixed1(0.0),
    }];
    let many = approximate_shared_control_points::<1>(1, &sets, limits(1e-12, 4)).unwrap();
    assert_eq!(one.knots, many.knots);
    assert_eq!(one.control_points, many.control_points[0]);
    assert_eq!(one.max_residual, many.max_residual);
}

// ---- 5: curves in space and plane ----

#[test]
fn curves_come_out_on_one_knot_vector() {
    let t = t9();
    let pa: Vec<Point3> = t.iter().map(|&x| Point3::new(x, curve_a(x), 0.0)).collect();
    let pb: Vec<Point3> = t.iter().map(|&x| Point3::new(x, curve_b(x), 1.0)).collect();
    let sets = [
        PointSet3 {
            parameters: &t,
            points: &pa,
            start: EndCondition::Fixed {
                position: pa[0],
                derivatives: &[],
            },
            end: EndCondition::Fixed {
                position: pa[8],
                derivatives: &[],
            },
        },
        PointSet3 {
            parameters: &t,
            points: &pb,
            start: EndCondition::Fixed {
                position: pb[0],
                derivatives: &[],
            },
            end: EndCondition::Fixed {
                position: pb[8],
                derivatives: &[],
            },
        },
    ];
    let r = approximate_curves_shared(1, &sets, limits(1e-12, 2)).unwrap();
    assert_eq!(r.curves.len(), 2);
    assert!(r.curves[0].knots() == r.curves[1].knots());
    assert_eq!(
        r.curves[0].knots().as_slice(),
        &[0.0, 0.0, 0.25, 0.75, 1.0, 1.0]
    );
    for (curve, points) in r.curves.iter().zip([&pa, &pb]) {
        assert!(curve.weights().iter().all(|&w| w == 1.0));
        for (&ti, p) in t.iter().zip(points.iter()) {
            let q = curve.point_at(ti).unwrap();
            let d = ((q.x - p.x).powi(2) + (q.y - p.y).powi(2) + (q.z - p.z).powi(2)).sqrt();
            assert!(d <= 1e-12);
        }
    }
    // The plane gives the same knots and the same x, y bits.
    let flat_a: Vec<Point2> = pa.iter().map(|p| Point2::new(p.x, p.y)).collect();
    let flat_b: Vec<Point2> = pb.iter().map(|p| Point2::new(p.x, p.y)).collect();
    let sets2 = [
        PointSet2 {
            parameters: &t,
            points: &flat_a,
            start: EndCondition::Fixed {
                position: flat_a[0],
                derivatives: &[],
            },
            end: EndCondition::Fixed {
                position: flat_a[8],
                derivatives: &[],
            },
        },
        PointSet2 {
            parameters: &t,
            points: &flat_b,
            start: EndCondition::Fixed {
                position: flat_b[0],
                derivatives: &[],
            },
            end: EndCondition::Fixed {
                position: flat_b[8],
                derivatives: &[],
            },
        },
    ];
    let r2 = approximate_curves_shared_2d(1, &sets2, limits(1e-12, 2)).unwrap();
    assert!(r2.curves[0].knots() == r.curves[0].knots());
    for (c2, c3) in r2.curves.iter().zip(&r.curves) {
        for (p, q) in c2.control_points().iter().zip(c3.control_points()) {
            assert_eq!((p.u, p.v), (q.x, q.y));
        }
    }
}

#[test]
fn curves_in_space_pass_on_the_derivatives_of_every_end() {
    // Two sets with different derivatives at all four ends. The fit of the
    // bare rows says what the curves must be.
    let t = t9();
    let rows: [Vec<[f64; 3]>; 2] = [5.0, 7.0].map(|a: f64| {
        let row = |&x: &f64| [x, (a * x).sin(), x * x - x];
        t.iter().map(row).collect()
    });
    let starts = [
        vec![[1.0, 5.0, -1.0], [0.5, -2.0, 3.0]],
        vec![[1.5, 6.0, -2.0]],
    ];
    let ends = [vec![[2.0, 1.5, 2.5]], vec![[0.5, 4.0, 1.0]]];
    let row_sets = [0, 1].map(|i| RowSet {
        parameters: &t,
        rows: &rows[i],
        start: EndCondition::Fixed {
            position: rows[i][0],
            derivatives: &starts[i],
        },
        end: EndCondition::Fixed {
            position: rows[i][8],
            derivatives: &ends[i],
        },
    });
    let l = limits(0.5, 4);
    let want = approximate_shared_control_points::<3>(3, &row_sets, l).unwrap();
    assert!(want.max_residual > 0.0 && want.worst.0 == 1 && want.worst.1 > 0);

    let points = rows.each_ref().map(|rows| -> Vec<Point3> {
        rows.iter().map(|r| Point3::new(r[0], r[1], r[2])).collect()
    });
    let vectors = |of: &Vec<[f64; 3]>| -> Vec<Vector3> {
        of.iter().map(|v| Vector3::new(v[0], v[1], v[2])).collect()
    };
    let (starts, ends) = (starts.each_ref().map(vectors), ends.each_ref().map(vectors));
    let sets = [0, 1].map(|i| PointSet3 {
        parameters: &t,
        points: &points[i],
        start: EndCondition::Fixed {
            position: points[i][0],
            derivatives: &starts[i],
        },
        end: EndCondition::Fixed {
            position: points[i][8],
            derivatives: &ends[i],
        },
    });
    let got = approximate_curves_shared(3, &sets, l).unwrap();
    assert_eq!(got.curves.len(), 2);
    for (curve, want_control) in got.curves.iter().zip(&want.control_points) {
        let control: Vec<[f64; 3]> = curve
            .control_points()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        assert!(curve.knots() == &want.knots);
        assert_eq!(&control, want_control);
    }
    assert_eq!(got.max_residual, want.max_residual);
    assert_eq!(got.worst, want.worst);
}

#[test]
fn curves_in_the_plane_pass_on_the_derivatives_of_every_end() {
    // Two sets with different derivatives at all four ends. The fit of the
    // bare rows says what the curves must be.
    let t = t9();
    let rows: [Vec<[f64; 2]>; 2] = [5.0, 7.0].map(|a: f64| {
        let row = |&x: &f64| [x, (a * x).sin()];
        t.iter().map(row).collect()
    });
    let starts = [vec![[1.0, 5.0], [0.5, -2.0]], vec![[1.5, 6.0]]];
    let ends = [vec![[2.0, 1.5]], vec![[0.5, 4.0]]];
    let row_sets = [0, 1].map(|i| RowSet {
        parameters: &t,
        rows: &rows[i],
        start: EndCondition::Fixed {
            position: rows[i][0],
            derivatives: &starts[i],
        },
        end: EndCondition::Fixed {
            position: rows[i][8],
            derivatives: &ends[i],
        },
    });
    let l = limits(0.5, 4);
    let want = approximate_shared_control_points::<2>(3, &row_sets, l).unwrap();
    assert!(want.max_residual > 0.0 && want.worst.0 == 1 && want.worst.1 > 0);

    let points = rows
        .each_ref()
        .map(|rows| -> Vec<Point2> { rows.iter().map(|r| Point2::new(r[0], r[1])).collect() });
    let vectors = |of: &Vec<[f64; 2]>| -> Vec<Vector2> {
        of.iter().map(|v| Vector2::new(v[0], v[1])).collect()
    };
    let (starts, ends) = (starts.each_ref().map(vectors), ends.each_ref().map(vectors));
    let sets = [0, 1].map(|i| PointSet2 {
        parameters: &t,
        points: &points[i],
        start: EndCondition::Fixed {
            position: points[i][0],
            derivatives: &starts[i],
        },
        end: EndCondition::Fixed {
            position: points[i][8],
            derivatives: &ends[i],
        },
    });
    let got = approximate_curves_shared_2d(3, &sets, l).unwrap();
    assert_eq!(got.curves.len(), 2);
    for (curve, want_control) in got.curves.iter().zip(&want.control_points) {
        let control: Vec<[f64; 2]> = curve.control_points().iter().map(|p| [p.u, p.v]).collect();
        assert!(curve.knots() == &want.knots);
        assert_eq!(&control, want_control);
    }
    assert_eq!(got.max_residual, want.max_residual);
    assert_eq!(got.worst, want.worst);
}

// ---- 6: the domain, at and just off ----

#[test]
fn the_curves_must_share_the_ends_of_their_domain_exactly() {
    let t = t9();
    let ra = rows_of(&t, curve_a);
    let make = |t2: &'static [f64], rows: &'static [[f64; 1]]| -> Result<_, FitError> {
        let sets = [
            RowSet {
                parameters: &t,
                rows: &ra,
                start: fixed1(0.0),
                end: fixed1(0.0),
            },
            RowSet {
                parameters: t2,
                rows,
                start: fixed1(0.0),
                end: fixed1(0.0),
            },
        ];
        approximate_shared_control_points::<1>(1, &sets, limits(1e-12, 4)).map(|r| r.knots)
    };
    const ROWS: [[f64; 1]; 3] = [[0.0], [0.5], [0.0]];
    // Equal ends are accepted (the result may be any success or stop).
    static SAME: [f64; 3] = [0.0, 0.5, 1.0];
    assert!(!matches!(
        make(&SAME, &ROWS),
        Err(FitError::DomainMismatch { .. })
    ));
    // One ulp off at either end, on the second curve.
    static LATE_START: [f64; 3] = [1.1102230246251565e-16, 0.5, 1.0];
    static SHORT_END: [f64; 3] = [0.0, 0.5, 0.9999999999999999];
    static LONG_END: [f64; 3] = [0.0, 0.5, 1.0000000000000002];
    for bad in [&LATE_START, &SHORT_END, &LONG_END] {
        assert_eq!(
            make(bad, &ROWS).unwrap_err(),
            FitError::DomainMismatch { curve: 1 }
        );
    }
}

// ---- 7: arguments, in the order they are checked ----

#[test]
fn arguments_are_checked_in_order() {
    let none: [RowSet<'_, 1>; 0] = [];
    let l = limits(1e-9, 3);
    // 1. The degree, ahead of the number of sets. 2. No sets.
    assert!(matches!(
        approximate_shared_control_points::<1>(0, &none, l).unwrap_err(),
        FitError::Nurbs(_)
    ));
    assert_eq!(
        approximate_shared_control_points::<1>(1, &none, l).unwrap_err(),
        FitError::NoCurves
    );
    let t = [0.0, 0.5, 1.0];
    let rows = [[0.0], [1.0], [0.0]];
    let ok = RowSet {
        parameters: &t,
        rows: &rows,
        start: EndCondition::Free,
        end: EndCondition::Free,
    };
    let short = RowSet {
        rows: &rows[..2],
        ..ok
    };
    let nan_rows = [[0.0], [f64::NAN], [0.0]];
    let nan = RowSet {
        rows: &nan_rows,
        ..ok
    };
    // 3. Each set's own cheap checks (as for one curve), in set order, ahead
    // of every set's solve: the NaN row of the first set waits for the count
    // of the second.
    for sets in [[short, nan], [nan, short]] {
        assert_eq!(
            approximate_shared_control_points::<1>(1, &sets, l).unwrap_err(),
            FitError::PointCountMismatch {
                parameters: 3,
                points: 2
            }
        );
    }
    // 4. The ends of a set's domain against the first set's, right after
    // that set's own checks, and also ahead of any solve.
    let t_long = [0.0, 0.5, 2.0];
    let long = RowSet {
        parameters: &t_long,
        ..ok
    };
    assert_eq!(
        approximate_shared_control_points::<1>(1, &[nan, long], l).unwrap_err(),
        FitError::DomainMismatch { curve: 1 }
    );
    // 5. The derivatives of every set, then the end conditions of every set.
    // With no knot allowed there are two control points.
    let held = |derivatives: &'static [[f64; 1]]| EndCondition::Fixed {
        position: [0.0],
        derivatives,
    };
    let three_conditions = RowSet {
        start: held(&[[1.0]]),
        end: held(&[]),
        ..ok
    };
    let two_derivatives = RowSet {
        start: held(&[[1.0], [1.0]]),
        ..ok
    };
    let run = |sets: &[RowSet<'_, 1>]| {
        approximate_shared_control_points::<1>(1, sets, limits(1e-9, 0)).unwrap_err()
    };
    assert_eq!(
        run(&[three_conditions, two_derivatives]),
        FitError::TooManyDerivatives { count: 2, max: 1 }
    );
    assert_eq!(
        run(&[nan, three_conditions]),
        FitError::TooManyEndConditions { count: 3, max: 2 }
    );
    // 6. The solves, in set order: one curve's errors, unchanged.
    assert_eq!(
        approximate_shared_control_points::<1>(1, &[ok, nan], l).unwrap_err(),
        FitError::NonFinitePoint { index: 1 }
    );
}

#[test]
fn places_for_knots_come_from_every_curve() {
    // The second curve has a corner at 1/2 and both curves get a knot there.
    // The first has no row between its fixed ends, so nothing determines its
    // middle control point. That is a stop, though the second alone succeeds.
    let (ta, ra) = ([0.0, 1.0], [[0.0], [1.0]]);
    let tb = [0.0, 0.5, 1.0];
    let rb = [[0.0], [1.0], [0.0]];
    let a = RowSet {
        parameters: &ta,
        rows: &ra,
        start: fixed1(0.0),
        end: fixed1(1.0),
    };
    let b = RowSet {
        parameters: &tb,
        rows: &rb,
        start: fixed1(0.0),
        end: fixed1(0.0),
    };
    assert!(approximate_shared_control_points::<1>(1, &[b], limits(1e-12, 1)).is_ok());
    let e = approximate_shared_control_points::<1>(1, &[a, b], limits(1e-12, 1)).unwrap_err();
    let (reason, achieved, interior) = stopped(e);
    assert_eq!(reason, StopReason::SchoenbergWhitney { basis: 1 });
    assert_eq!((achieved, interior), (1.0, 0));
    // With one row of its own inside, anywhere, it succeeds.
    let (ta, ra) = ([0.0, 0.25, 1.0], [[0.0], [0.25], [1.0]]);
    let a = RowSet {
        parameters: &ta,
        rows: &ra,
        ..a
    };
    let r = approximate_shared_control_points::<1>(1, &[a, b], limits(1e-12, 1)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.5, 1.0, 1.0]);
}

#[test]
fn the_ends_of_one_curve_can_call_for_knots_in_all() {
    // Two derivatives at both ends of y = t^3 need two interior knots. The
    // other curve is a line with free ends, and gets them too.
    let t = t9();
    let cube = rows_of(&t, |x| x * x * x);
    let line = rows_of(&t, |x| x);
    let sets = [
        RowSet {
            parameters: &t,
            rows: &line,
            start: EndCondition::Free,
            end: EndCondition::Free,
        },
        RowSet {
            parameters: &t,
            rows: &cube,
            start: EndCondition::Fixed {
                position: [0.0],
                derivatives: &[[0.0], [0.0]],
            },
            end: EndCondition::Fixed {
                position: [1.0],
                derivatives: &[[3.0], [6.0]],
            },
        },
    ];
    // In either order.
    for sets in [sets, [sets[1], sets[0]]] {
        let r = approximate_shared_control_points::<1>(3, &sets, limits(1e-12, 2)).unwrap();
        assert_eq!(&r.knots.as_slice()[4..6], &[0.25, 0.625]);
    }
    assert_eq!(
        approximate_shared_control_points::<1>(3, &sets, limits(1e-12, 1)).unwrap_err(),
        FitError::TooManyEndConditions { count: 6, max: 5 }
    );
}

#[test]
fn the_ends_of_several_curves_do_not_add_up() {
    // Two identical curves, each with two derivatives at both ends: six end
    // conditions apiece, so two interior knots. The need of one curve is the
    // need of both, not the sum of them.
    let t: Vec<f64> = (0..30).map(f64::from).collect();
    let rows: Vec<[f64; 1]> = t.iter().map(|&x| [x]).collect();
    let derivatives = [[1.0], [0.0]];
    let set = RowSet {
        parameters: &t,
        rows: &rows,
        start: EndCondition::Fixed {
            position: [0.0],
            derivatives: &derivatives,
        },
        end: EndCondition::Fixed {
            position: [29.0],
            derivatives: &derivatives,
        },
    };
    let one = approximate_shared_control_points::<1>(3, &[set], limits(1.0, 20)).unwrap();
    let two = approximate_shared_control_points::<1>(3, &[set, set], limits(1.0, 20)).unwrap();
    assert_eq!(one.knots.as_slice().len(), 10);
    assert_eq!(two.knots.as_slice(), one.knots.as_slice());
}

#[test]
fn a_knot_may_be_halfway_at_a_parameter_of_a_later_curve() {
    // The worst row is the second curve's first, which has an end for its
    // parameter, so the knot goes to the data parameter nearest the middle of
    // the domain. That is 0.5, a parameter of the second curve only; the
    // first curve's are 0.3 and 0.7, further from it. The second curve is a
    // V with its corner at 0.5, so with that knot it is met exactly.
    let ta = [0.0, 0.05, 0.3, 0.7, 1.0];
    let ra = [[0.0]; 5];
    let tb = [0.0, 0.4, 0.45, 0.5, 0.55, 0.6, 1.0];
    let rb = [[0.5], [0.1], [0.05], [0.0], [0.05], [0.1], [0.5]];
    let free = EndCondition::Free;
    let a = RowSet {
        parameters: &ta,
        rows: &ra,
        start: free,
        end: free,
    };
    let b = RowSet {
        parameters: &tb,
        rows: &rb,
        start: free,
        end: free,
    };
    let r = approximate_shared_control_points::<1>(1, &[a, b], limits(1e-9, 1)).unwrap();
    assert_eq!(r.knots.as_slice(), &[0.0, 0.0, 0.5, 1.0, 1.0]);
}

#[test]
fn an_overflow_after_a_knot_is_added_is_not_a_stop() {
    // Without a knot the second curve is fitted, and misses by far more than
    // the tolerance. The knot at 0.5 makes the four functions meet the four
    // rows, two of them 1e-6 apart and 2e308 apart in value: the control
    // points do not fit an f64. That is an error, not a stop short of the
    // tolerance.
    let t = [0.0, 0.5, 0.5 + 1e-6, 1.0];
    let flat = [[0.0]; 4];
    let big = [[0.0], [1e308], [-1e308], [0.0]];
    let free = EndCondition::Free;
    let set = |rows| RowSet {
        parameters: &t,
        rows,
        start: free,
        end: free,
    };
    let e = approximate_shared_control_points::<1>(2, &[set(&flat), set(&big)], limits(1.0, 10))
        .unwrap_err();
    assert_eq!(e, FitError::Overflow);
}
