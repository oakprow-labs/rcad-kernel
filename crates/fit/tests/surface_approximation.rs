//! Behavioural tests for a surface approximated to a tolerance.
//!
//! One knot is added at a time, in the direction whose trial fit leaves the
//! smaller sum of squared residuals. The tolerance is met when the largest
//! residual is `<=` it. Expected values were worked in exact rationals, apart
//! from this crate. Where residuals are equal in exact arithmetic, rounding
//! decides which row is first, and the cases here end the same either way.

use crate::support;

use geometry::Point3;
use rcad_fit::{
    Direction, FitError, FitTolerance, ParameterFault, RANK_RATIO_MIN, StopReason, SurfaceLimits,
    approximate_surface, approximate_surface_control_points,
};
use support::{Random, column_bits, naive_basis, naive_spline};

fn limits(tolerance: f64, u: usize, v: usize) -> SurfaceLimits {
    SurfaceLimits {
        tolerance: FitTolerance::new(tolerance).unwrap(),
        max_u_interior_knots: u,
        max_v_interior_knots: v,
    }
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn grid(up: &[f64], vp: &[f64], z: impl Fn(f64, f64) -> f64) -> Vec<Point3> {
    up.iter()
        .flat_map(|&u| vp.iter().map(move |&v| (u, v)))
        .map(|(u, v)| Point3::new(u, v, z(u, v)))
        .collect()
}

fn eighths(n: usize) -> Vec<f64> {
    (0..=n).map(|i| i as f64 / n as f64).collect()
}

/// What a stop says: reason, direction, achieved, and the two knot counts.
fn stopped(e: FitError) -> (StopReason, Option<Direction>, f64, (usize, usize)) {
    match e {
        FitError::SurfaceToleranceNotMet {
            reason,
            direction,
            achieved,
            u_interior_knots,
            v_interior_knots,
            ..
        } => (
            reason,
            direction,
            achieved,
            (u_interior_knots, v_interior_knots),
        ),
        other => panic!("not a stop: {other:?}"),
    }
}

fn interior(k: &nurbs::KnotVector) -> Vec<f64> {
    let p = k.degree();
    let all = k.as_slice();
    all[p + 1..all.len() - p - 1].to_vec()
}

// ---- 1: a ridge across u takes one knot, in u ----

#[test]
fn a_ridge_across_u_takes_one_knot_in_u() {
    // z = |u - 1/2| on 5 by 4, degree (1, 1). With no knot the best plane is
    // z = 0.3 (the mean of 1/2, 1/4, 0, 1/4, 1/2 is 0.3), so the largest
    // miss is 0.3, at u = 1/2. One knot in u at 1/2 fits it. A knot in v
    // would leave 0.3, so even with v allowed it is u that is chosen.
    let (up, vp) = (eighths(4), [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]);
    let points = grid(&up, &vp, |u, _| (u - 0.5).abs());
    let err = approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 0, 0)).unwrap_err();
    let (reason, direction, achieved, counts) = stopped(err);
    assert_eq!(
        (reason, direction, counts),
        (StopReason::KnotBudget, None, (0, 0))
    );
    assert!(close(achieved, 0.3, 1e-14), "{achieved}");
    for (u, v) in [(1, 0), (1, 1), (9, 9)] {
        let fit = approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, u, v)).unwrap();
        assert_eq!(fit.surface.u_knots().as_slice(), [0.0, 0.0, 0.5, 1.0, 1.0]);
        assert_eq!(fit.surface.v_knots().as_slice(), [0.0, 0.0, 1.0, 1.0]);
        assert!(fit.max_residual <= 1e-12);
    }
}

#[test]
fn a_ridge_across_v_takes_one_knot_in_v() {
    let (up, vp) = ([0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], eighths(4));
    let points = grid(&up, &vp, |_, v| (v - 0.5).abs());
    let fit = approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 9, 9)).unwrap();
    assert_eq!(fit.surface.u_knots().as_slice(), [0.0, 0.0, 1.0, 1.0]);
    assert_eq!(fit.surface.v_knots().as_slice(), [0.0, 0.0, 0.5, 1.0, 1.0]);
}

// ---- 2: the tolerance at, just under and just over ----

#[test]
fn the_tolerance_is_met_at_and_over_but_not_under() {
    // The first fit misses by 0.3 (test 1). Its exact value, as the crate
    // computes it, decides: at it is met (<=), one step up is, one step down
    // is not.
    let (up, vp) = (eighths(4), eighths(3));
    let points = grid(&up, &vp, |u, _| (u - 0.5).abs());
    let first =
        stopped(approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 0, 0)).unwrap_err()).2;
    assert!(close(first, 0.3, 1e-14));
    let at = approximate_surface(1, 1, &up, &vp, &points, limits(first, 0, 0)).unwrap();
    assert_eq!(at.max_residual, first);
    assert!(approximate_surface(1, 1, &up, &vp, &points, limits(first.next_up(), 0, 0)).is_ok());
    let (reason, _, achieved, _) = stopped(
        approximate_surface(1, 1, &up, &vp, &points, limits(first.next_down(), 0, 0)).unwrap_err(),
    );
    assert_eq!((reason, achieved), (StopReason::KnotBudget, first));
}

// ---- 3: the budget of each direction, at and just under ----

fn kinked() -> (Vec<f64>, Vec<f64>, Vec<Point3>) {
    // z = f(u) + |v - 1/2|, where f rises to 1 at u = 1/4, falls to 1/2 at 3/4
    // and rises to 1: 9 by 5 points.
    let f = |u: f64| match u {
        u if u <= 0.25 => 4.0 * u,
        u if u <= 0.75 => 1.0 - (u - 0.25),
        u => 0.5 + 2.0 * (u - 0.75),
    };
    let (up, vp) = (eighths(8), eighths(4));
    let points = grid(&up, &vp, |u, v| f(u) + (v - 0.5).abs());
    (up, vp, points)
}

#[test]
fn each_direction_has_its_own_budget() {
    let (up, vp, points) = kinked();
    let run = |u, v| approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, u, v));
    // Unlimited: knots 1/4, 5/8, 3/4 in u (the second is not on a kink: it is
    // the middle of the span after the first, where the end row is worst) and
    // 1/2 in v, and an exact fit.
    let fit = run(9, 9).unwrap();
    assert_eq!(interior(fit.surface.u_knots()), [0.25, 0.625, 0.75]);
    assert_eq!(interior(fit.surface.v_knots()), [0.5]);
    assert!(fit.max_residual <= 1e-12);
    // Exactly the knots it uses are enough; one fewer in either is not.
    assert!(run(3, 1).is_ok());
    let (reason, direction, _, counts) = stopped(run(3, 0).unwrap_err());
    assert_eq!(
        (reason, direction, counts),
        (StopReason::KnotBudget, None, (3, 0))
    );
    let cases = [
        ((2, 1), 0.16521739130434782, (2, 1)),
        ((1, 1), 0.27310924369747897, (1, 1)),
        ((2, 0), 0.530521472392638, (2, 0)),
    ];
    for ((u, v), expected, counts) in cases {
        let (reason, _, achieved, got) = stopped(run(u, v).unwrap_err());
        assert_eq!(reason, StopReason::KnotBudget, "{u} {v}");
        assert!(close(achieved, expected, 1e-13), "{u} {v}: {achieved}");
        assert_eq!(got, counts);
    }
}

#[test]
fn equal_features_in_one_direction_take_no_knot_in_the_other() {
    // Three equal teeth across u, sharing their valleys, and nothing along v:
    // kinks at 1/6, 1/3, 1/2, 2/3 and 5/6 on 13 by 5. Until every tooth has
    // its knots the largest residual does not fall: it is 0.269, 0.289, 0.299,
    // 0.292, 0.307 and then 0, so each of the first steps looks worse than a
    // knot in v, which changes nothing. The sum of squares falls with every
    // knot in u: 2.16, 2.01, 1.80, 1.09, 0.91, 0.
    let teeth = |u: f64| ((3.0 * u).fract() - 0.5).abs();
    let (up, vp) = (eighths(12), eighths(4));
    let points = grid(&up, &vp, |u, _| teeth(u));
    let fit = approximate_surface(1, 1, &up, &vp, &points, limits(1e-9, 12, 12)).unwrap();
    let sixths = [2, 4, 6, 8, 10].map(|i: usize| up[i]);
    assert_eq!(interior(fit.surface.u_knots()), sixths);
    assert!(interior(fit.surface.v_knots()).is_empty());
    // And along v.
    let points = grid(&vp, &up, |_, v| teeth(v));
    let fit = approximate_surface(1, 1, &vp, &up, &points, limits(1e-9, 12, 12)).unwrap();
    assert!(interior(fit.surface.u_knots()).is_empty());
    assert_eq!(interior(fit.surface.v_knots()), sixths);
}

#[test]
fn a_direction_at_its_budget_leaves_the_other_to_use_every_place() {
    // u may have one knot, v any number. Once u's is used, the largest
    // residual is in u's kinks and a knot in v cannot reduce it, but the
    // rule does not require progress, so v takes every data parameter, 1/4,
    // 1/2 and 3/4, and then there is no place left.
    let (up, vp, points) = kinked();
    let (reason, direction, achieved, counts) =
        stopped(approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 1, 9)).unwrap_err());
    assert_eq!(
        (reason, direction, counts),
        (StopReason::Stalled, None, (1, 3))
    );
    assert!(close(achieved, 0.27310924369747897, 1e-13));
}

// ---- 4: rows at one parameter that disagree end in Stalled ----

#[test]
fn a_floor_stalls_when_no_place_is_left() {
    // Two lines at u = 1/2, one at z = +1 and one at -1, so no surface comes
    // nearer than 1 to both. After a knot at 1/2 in u and one in v, the only
    // data parameters left are on knots.
    let (up, vp) = ([0.0, 0.5, 0.5, 1.0], [0.0, 0.5, 1.0]);
    let zs = [0.0, 1.0, -1.0, 0.0];
    let points: Vec<Point3> = up
        .iter()
        .zip(zs)
        .flat_map(|(&u, z)| vp.iter().map(move |&v| Point3::new(u, v, z)))
        .collect();
    for budget in [2usize, usize::MAX] {
        let (reason, direction, achieved, counts) = stopped(
            approximate_surface(1, 1, &up, &vp, &points, limits(0.1, budget, budget)).unwrap_err(),
        );
        assert_eq!(
            (reason, direction, counts),
            (StopReason::Stalled, None, (1, 1))
        );
        assert!(close(achieved, 1.0, 1e-13));
    }
    // With a budget of one in each direction, used up, it is the budget and
    // not the lack of places that stops it: the budget is looked at first.
    let (reason, ..) =
        stopped(approximate_surface(1, 1, &up, &vp, &points, limits(0.1, 1, 1)).unwrap_err());
    assert_eq!(reason, StopReason::KnotBudget);
}

// ---- 5: a knot that leaves a function without data ----

#[test]
fn a_knot_that_starves_a_function_stops_the_fit_and_names_the_direction() {
    // u parameters 0, 0, 1/2, 1 at degree 2: three functions, and a knot at
    // 1/2 would make a fourth that has no parameter above 1/2 and below 1
    // of its own. v has two parameters, so no place.
    let (up, vp) = ([0.0, 0.0, 0.5, 1.0], [0.0, 1.0]);
    let zs = [-1.0, -0.5, -1.5, 0.0];
    let points: Vec<Point3> = up
        .iter()
        .zip(zs)
        .flat_map(|(&u, z)| vp.iter().map(move |&v| Point3::new(u, v, z)))
        .collect();
    let (reason, direction, achieved, counts) =
        stopped(approximate_surface(2, 1, &up, &vp, &points, limits(1e-9, 9, 9)).unwrap_err());
    assert_eq!(reason, StopReason::SchoenbergWhitney { basis: 2 });
    assert_eq!((direction, counts), (Some(Direction::U), (0, 0)));
    assert!(close(achieved, 0.25, 1e-14));
    // The message names the direction too.
    let error = approximate_surface(2, 1, &up, &vp, &points, limits(1e-9, 9, 9)).unwrap_err();
    assert!(error.to_string().contains("in the u direction"), "{error}");
}

#[test]
fn a_knot_between_nearly_equal_parameters_stops_the_fit() {
    // Along u: degree 2, parameters 0, 1/2, 1/2 + 1e-13, 1, values 0, 1, -1, 0.
    // One knot makes four functions for four parameters, and the two close rows
    // are needed.
    let (up, vp) = ([0.0, 0.5, 0.5 + 1e-13, 1.0], [0.0, 1.0]);
    let zs = [0.0, 1.0, -1.0, 0.0];
    let points: Vec<Point3> = up
        .iter()
        .zip(zs)
        .flat_map(|(&u, z)| vp.iter().map(move |&v| Point3::new(u, v, z)))
        .collect();
    let (reason, direction, achieved, counts) =
        stopped(approximate_surface(2, 1, &up, &vp, &points, limits(1e-3, 9, 9)).unwrap_err());
    let StopReason::RankDeficient { ratio, .. } = reason else {
        panic!("{reason:?}");
    };
    assert!(ratio < RANK_RATIO_MIN);
    assert_eq!((direction, counts), (Some(Direction::U), (0, 0)));
    assert!(close(achieved, 1.0, 1e-9));
}

#[test]
fn when_both_directions_fail_the_first_is_reported() {
    // u: the starved function from two tests above (parameters 0, 0, 1/2, 1 at
    // degree 2). v: the nearly equal parameters of the test above, degree 2 at
    // 0, 1/2, 1/2 + 1e-13, 1. Each direction's only knot fails, in its own
    // way, and the stop names u's.
    let (up, vp) = ([0.0, 0.0, 0.5, 1.0], [0.0, 0.5, 0.5 + 1e-13, 1.0]);
    let (zu, zv) = ([-1.0, -0.5, -1.5, 0.0], [0.0, 1.0, -1.0, 0.0]);
    let points: Vec<Point3> = up
        .iter()
        .zip(zu)
        .flat_map(|(&u, a)| {
            vp.iter()
                .zip(zv)
                .map(move |(&v, b)| Point3::new(u, v, a + b))
        })
        .collect();
    let (reason, direction, _, counts) =
        stopped(approximate_surface(2, 2, &up, &vp, &points, limits(1e-9, 9, 9)).unwrap_err());
    assert_eq!(reason, StopReason::SchoenbergWhitney { basis: 2 });
    assert_eq!((direction, counts), (Some(Direction::U), (0, 0)));
    // With u not allowed a knot, v's failure is what is left.
    let (reason, direction, _, _) =
        stopped(approximate_surface(2, 2, &up, &vp, &points, limits(1e-9, 0, 9)).unwrap_err());
    assert!(
        matches!(reason, StopReason::RankDeficient { .. }),
        "{reason:?}"
    );
    assert_eq!(direction, Some(Direction::V));
}

// ---- 6: smooth surfaces need no knot ----

#[test]
fn a_biquadratic_needs_no_interior_knot() {
    let (up, vp) = (eighths(6), eighths(5));
    let points = grid(&up, &vp, |u, v| u * u + 2.0 * u * v - v * v + 0.5);
    let fit = approximate_surface(2, 2, &up, &vp, &points, limits(1e-9, 9, 9)).unwrap();
    assert!(interior(fit.surface.u_knots()).is_empty());
    assert!(interior(fit.surface.v_knots()).is_empty());
    assert!(fit.max_residual <= 1e-12);
}

// ---- 7: a known surface, within the tolerance at its points and between ----

#[test]
fn a_known_surface_is_met_to_the_tolerance_and_stays_close_between_points() {
    // A smooth bump and a ridge, sampled on 21 by 21 parameters. The tolerance
    // is met at the points; between them the fit is compared with the source
    // on 61 by 61 places, which is a measurement (0.76 of the tolerance), not a
    // bound.
    let source = |u: f64, v: f64| {
        0.5 * (-8.0 * ((u - 0.4).powi(2) + (v - 0.6).powi(2))).exp() + 0.1 * (3.0 * u).sin()
    };
    let (up, vp) = (eighths(20), eighths(20));
    let points = grid(&up, &vp, source);
    let tolerance = 1e-3;
    let fit = approximate_surface(3, 3, &up, &vp, &points, limits(tolerance, 12, 12)).unwrap();
    // Measured: 4 knots in each direction.
    assert_eq!(fit.surface.u_knots().control_point_count(), 8);
    assert_eq!(fit.surface.v_knots().control_point_count(), 8);
    assert!(fit.max_residual <= tolerance);
    let net: Vec<[f64; 3]> = fit
        .surface
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let (ku, kv) = (fit.surface.u_knots(), fit.surface.v_knots());
    let nv = kv.control_point_count();
    let mut worst = 0.0f64;
    for a in 0..=60 {
        for b in 0..=60 {
            let (u, v) = (a as f64 / 60.0, b as f64 / 60.0);
            // Mix the control points along v by the basis in u, then take
            // the spline they make at v, both by the textbook definition.
            let mut along_v = vec![[0.0; 3]; nv];
            for i in 0..ku.control_point_count() {
                let w = naive_basis(ku.as_slice(), i, 3, u);
                for j in 0..nv {
                    for x in 0..3 {
                        along_v[j][x] += w * net[i * nv + j][x];
                    }
                }
            }
            let z = naive_spline(kv.as_slice(), 3, &along_v, v)[2];
            worst = worst.max((z - source(u, v)).abs());
        }
    }
    assert!(worst <= 1.5 * tolerance, "{worst}");
}

// ---- 8: the knots are data parameters, increasing, and a stop reports its count ----

#[test]
fn added_knots_are_data_parameters_strictly_inside() {
    let mut random = Random::new(4);
    let mut params = |n: usize| -> Vec<f64> {
        (0..=n)
            .map(|i| match i {
                0 => 0.0,
                i if i == n => 1.0,
                i => i as f64 / n as f64 + random.between(-0.01, 0.01),
            })
            .collect()
    };
    let (up, vp) = (params(14), params(11));
    let points = grid(&up, &vp, |u, v| (7.0 * u).sin() * (5.0 * v).cos());
    for budget in 0..4 {
        let result = approximate_surface(2, 2, &up, &vp, &points, limits(1e-3, budget, budget));
        let (ku, kv) = match &result {
            Ok(fit) => (
                interior(fit.surface.u_knots()),
                interior(fit.surface.v_knots()),
            ),
            Err(e) => {
                let (reason, _, _, (nu, nv)) = stopped(*e);
                assert!(nu <= budget && nv <= budget);
                assert!(matches!(
                    reason,
                    StopReason::KnotBudget | StopReason::Stalled
                ));
                continue;
            }
        };
        for (knots, params) in [(ku, &up), (kv, &vp)] {
            assert!(knots.windows(2).all(|w| w[0] < w[1]));
            assert!(
                knots
                    .iter()
                    .all(|k| params.contains(k) && 0.0 < *k && *k < 1.0)
            );
        }
    }
    // A stop at a budget of exactly `b` in each direction uses `b` or fewer
    // in each, and `b` in at least one.
    let e = approximate_surface(2, 2, &up, &vp, &points, limits(1e-9, 2, 2)).unwrap_err();
    let (reason, _, _, (nu, nv)) = stopped(e);
    assert_eq!(reason, StopReason::KnotBudget);
    assert_eq!((nu, nv), (2, 2));
}

// ---- 9: the same data through the rows API, and with the directions swapped ----

#[test]
fn the_point_and_row_functions_agree_bit_for_bit() {
    let (up, vp, points) = kinked();
    let rows: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let a = approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 9, 9)).unwrap();
    let b = approximate_surface_control_points(1, 1, &up, &vp, &rows, limits(1e-12, 9, 9)).unwrap();
    assert_eq!(&b.u_knots, a.surface.u_knots());
    assert_eq!(&b.v_knots, a.surface.v_knots());
    assert_eq!(a.max_residual.to_bits(), b.max_residual.to_bits());
    assert_eq!(a.worst, b.worst);
    let net: Vec<[f64; 3]> = a
        .surface
        .control_points()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    for column in 0..3 {
        assert_eq!(
            column_bits(&net, column),
            column_bits(&b.control_points, column)
        );
    }
    // Run again: the same.
    let c = approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 9, 9)).unwrap();
    assert_eq!(a, c);
}

#[test]
fn swapping_the_directions_swaps_the_result() {
    let mut random = Random::new(17);
    let (up, vp) = (eighths(9), eighths(12));
    // A smooth surface with a little noise, so that no two rows tie.
    let rows: Vec<[f64; 1]> = up
        .iter()
        .flat_map(|&u| vp.iter().map(move |&v| (u, v)))
        .map(|(u, v)| [(3.0 * u).sin() * (2.0 * v).cos() + random.between(-0.002, 0.002)])
        .collect();
    let swapped: Vec<[f64; 1]> = (0..vp.len())
        .flat_map(|l| (0..up.len()).map(move |k| (k, l)))
        .map(|(k, l)| rows[k * vp.len() + l])
        .collect();
    let lim = limits(0.01, 6, 6);
    let a = approximate_surface_control_points(2, 3, &up, &vp, &rows, lim).unwrap();
    let b = approximate_surface_control_points(3, 2, &vp, &up, &swapped, lim).unwrap();
    // Measured: three knots in u and none in v, so the swap is not trivial.
    assert!(a.u_knots.control_point_count() > 3);
    assert_eq!(a.u_knots, b.v_knots);
    assert_eq!(a.v_knots, b.u_knots);
    assert!(close(a.max_residual, b.max_residual, 1e-12));
    let (nu, nv) = (
        a.u_knots.control_point_count(),
        a.v_knots.control_point_count(),
    );
    for i in 0..nu {
        for j in 0..nv {
            assert!(close(
                a.control_points[i * nv + j][0],
                b.control_points[j * nu + i][0],
                1e-11
            ));
        }
    }
}

#[test]
fn the_reported_residual_is_the_surface_s_own() {
    // Noisy data, so that no two rows tie. The distances are taken from the
    // surface itself.
    let mut random = Random::new(99);
    let (up, vp) = (eighths(10), eighths(7));
    let points: Vec<Point3> = grid(&up, &vp, |u, v| (4.0 * u).sin() + v * v)
        .iter()
        .map(|p| {
            let mut noise = || random.between(-0.05, 0.05);
            Point3::new(p.x + noise(), p.y + noise(), p.z + noise())
        })
        .collect();
    let fit = approximate_surface(2, 3, &up, &vp, &points, limits(0.075, 5, 5)).unwrap();
    let mut worst = (0.0, (0, 0));
    for (k, &u) in up.iter().enumerate() {
        for (l, &v) in vp.iter().enumerate() {
            let (s, p) = (
                fit.surface.point_at(u, v).unwrap(),
                points[k * vp.len() + l],
            );
            let d = (s.x - p.x).hypot(s.y - p.y).hypot(s.z - p.z);
            if d > worst.0 {
                worst = (d, (k, l));
            }
        }
    }
    assert_eq!(fit.worst, worst.1);
    // Not on the diagonal and not a corner, so the indices cannot be swapped.
    assert_ne!(fit.worst.0, fit.worst.1);
    assert!(close(fit.max_residual, worst.0, 1e-13));
    assert!(fit.surface.weights().iter().all(|&w| w == 1.0));
}

#[test]
fn the_size_of_the_data_changes_nothing() {
    // A power of two scales every step of the fit exactly. The squares of
    // these residuals are beyond an f64 on both sides.
    let (up, vp, points) = kinked();
    let run = |scale: f64| {
        let rows: Vec<[f64; 1]> = points.iter().map(|p| [p.z * scale]).collect();
        approximate_surface_control_points(1, 1, &up, &vp, &rows, limits(0.2 * scale, 9, 9))
            .unwrap()
    };
    let one = run(1.0);
    assert_eq!(interior(&one.u_knots), [0.25, 0.625]);
    assert_eq!(interior(&one.v_knots), [0.5]);
    for power in [600, -600] {
        let scale = 2.0f64.powi(power);
        let other = run(scale);
        assert_eq!(
            (&other.u_knots, &other.v_knots),
            (&one.u_knots, &one.v_knots)
        );
        assert_eq!(other.max_residual, one.max_residual * scale);
        for (a, b) in one.control_points.iter().zip(&other.control_points) {
            assert_eq!(a[0] * scale, b[0]);
        }
    }
}

#[test]
fn the_domain_is_that_of_the_parameters() {
    // The kinks again with u from -4 to 4 and v from 16 to 18: the same knots,
    // moved along.
    let (up, vp, points) = kinked();
    let up: Vec<f64> = up.iter().map(|u| 8.0 * u - 4.0).collect();
    let vp: Vec<f64> = vp.iter().map(|v| 2.0 * v + 16.0).collect();
    let fit = approximate_surface(1, 1, &up, &vp, &points, limits(1e-12, 9, 9)).unwrap();
    assert_eq!(
        fit.surface.u_knots().as_slice(),
        [-4.0, -4.0, -2.0, 1.0, 2.0, 4.0, 4.0]
    );
    assert_eq!(
        fit.surface.v_knots().as_slice(),
        [16.0, 16.0, 17.0, 18.0, 18.0]
    );
}

// ---- 10: the order of the checks ----

#[test]
fn errors_come_in_the_documented_order() {
    let run = |du: usize, dv: usize, u: &[f64], v: &[f64], rows: &[[f64; 1]]| {
        approximate_surface_control_points(du, dv, u, v, rows, limits(1e-3, 2, 2))
    };
    let fault = |direction, fault| Err(FitError::GridParameters { direction, fault });
    let ok_u = [0.0, 0.5, 1.0];
    let ok_v = [0.0, 1.0];
    let rows = [[0.0]; 6];
    assert!(run(1, 1, &ok_u, &ok_v, &rows).is_ok());
    // 1: degrees, u first, 0 and one over the maximum.
    for (du, dv, bad) in [
        (0, 1, 0),
        (1, 0, 0),
        (nurbs::MAX_DEGREE + 1, 1, nurbs::MAX_DEGREE + 1),
        (0, nurbs::MAX_DEGREE + 1, 0),
        (nurbs::MAX_DEGREE + 1, 0, nurbs::MAX_DEGREE + 1),
    ] {
        assert_eq!(
            run(du, dv, &[f64::NAN], &ok_v, &[]).map(|_| ()),
            Err(FitError::Nurbs(nurbs::NurbsError::InvalidDegree {
                degree: bad
            }))
        );
    }
    assert!(run(nurbs::MAX_DEGREE, 1, &ok_u, &ok_v, &rows).is_err());
    // 2: the count of rows.
    assert_eq!(
        run(1, 1, &[f64::NAN, 1.0], &ok_v, &rows[..3]).map(|_| ()),
        Err(FitError::GridCountMismatch {
            expected: 4,
            found: 3
        })
    );
    // Also where a direction has too few.
    assert_eq!(
        run(1, 1, &[0.0], &[0.0, 0.5, 1.0], &rows[..5]).map(|_| ()),
        Err(FitError::GridCountMismatch {
            expected: 3,
            found: 5
        })
    );
    // 3: too few, u first.
    assert_eq!(
        run(1, 1, &[0.0], &[f64::NAN], &[[0.0]]).map(|_| ()),
        Err(FitError::TooFewPoints { count: 1 })
    );
    // 4: parameters: not finite, then not sorted, then no domain, u before v.
    assert_eq!(
        run(1, 1, &[0.0, f64::NAN, 1.0], &[1.0, 0.0], &rows).map(|_| ()),
        fault(Direction::U, ParameterFault::NonFinite { index: 1 })
    );
    assert_eq!(
        run(1, 1, &[0.0, 0.7, 0.6], &[0.0, f64::NAN], &rows).map(|_| ()),
        fault(Direction::U, ParameterFault::NotSorted { index: 2 })
    );
    // One that is both is not finite.
    assert_eq!(
        run(1, 1, &[0.0, f64::NEG_INFINITY, 1.0], &ok_v, &rows).map(|_| ()),
        fault(Direction::U, ParameterFault::NonFinite { index: 1 })
    );
    // The first faulty index decides, not the kind of fault.
    assert_eq!(
        run(1, 1, &[0.5, 0.2, f64::NAN], &ok_v, &rows).map(|_| ()),
        fault(Direction::U, ParameterFault::NotSorted { index: 1 })
    );
    assert_eq!(
        run(1, 1, &[0.5, 0.5, 0.5], &[0.0, f64::NAN], &rows).map(|_| ()),
        fault(Direction::U, ParameterFault::EmptyDomain { parameter: 0.5 })
    );
    assert_eq!(
        run(1, 1, &ok_u, &[0.0, 0.0], &rows[..6]).map(|_| ()),
        fault(Direction::V, ParameterFault::EmptyDomain { parameter: 0.0 })
    );
    // 5: an end beyond MAX_KNOT (2^20), at the limit accepted.
    let limit = 1048576.0f64;
    let rows4 = [[0.0]; 4];
    assert!(run(1, 1, &[0.0, limit], &[0.0, 1.0], &rows4).is_ok());
    assert!(matches!(
        run(1, 1, &[0.0, limit.next_up()], &[0.0, 1.0], &rows4),
        Err(FitError::Nurbs(nurbs::NurbsError::KnotOutOfRange { .. }))
    ));
    // 6: a row that is not finite, then the first fit.
    let mut bad = [[0.0]; 6];
    bad[4] = [f64::INFINITY];
    assert_eq!(
        run(1, 1, &ok_u, &ok_v, &bad).map(|_| ()),
        Err(FitError::NonFinitePoint { index: 4 })
    );
    assert_eq!(
        run(
            2,
            1,
            &ok_u,
            &ok_v,
            &[[f64::MAX], [-f64::MAX], [0.0], [0.0], [0.0], [0.0]]
        )
        .map(|_| ()),
        Err(FitError::Overflow)
    );
    // The first fit's own parameter errors, with a direction: of the three
    // functions of degree 2, the second has the support (0, 1) and no
    // parameter inside it.
    assert_eq!(
        run(2, 1, &[0.0, 1.0], &ok_v, &rows4).map(|_| ()),
        fault(Direction::U, ParameterFault::SchoenbergWhitney { basis: 1 })
    );
}

// ---- the choice of a direction is by squares ----

#[test]
fn the_smaller_sum_of_squares_decides_and_not_the_smaller_sum() {
    // Degree (1, 1) on 4 by 4. In exact rationals, a knot in u leaves misses
    // that add up to 8, with squares adding up to 59/12 and the largest 53/60.
    // One in v leaves 7, 179/30 and 8/5. By squares u is chosen, and is within
    // 0.9 at once. By plain sums v would be, which is not.
    let p = [0.0, 1.0, 2.0, 3.0];
    let rows = [
        1.0, 1.0, 1.0, 3.0, 2.0, 1.0, 1.0, 2.0, 3.0, 1.0, 1.0, 2.0, 0.0, 1.0, 1.0, 1.0,
    ]
    .map(|z| [z]);
    let run = |tolerance, u, v| {
        approximate_surface_control_points(1, 1, &p, &p, &rows, limits(tolerance, u, v))
    };
    let only_u = stopped(run(1e-9, 1, 0).unwrap_err()).2;
    let only_v = stopped(run(1e-9, 0, 1).unwrap_err()).2;
    assert!(close(only_u, 53.0 / 60.0, 1e-13), "{only_u}");
    assert!(close(only_v, 1.6, 1e-13), "{only_v}");
    let fit = run(0.9, 1, 1).unwrap();
    assert_eq!(interior(&fit.u_knots).len(), 1);
    assert_eq!(interior(&fit.v_knots).len(), 0);
}

// ---- among equal residuals the first row is the worst ----

#[test]
fn among_equal_residuals_the_first_row_is_the_worst() {
    // A constant is fitted bit for bit, so every residual is exactly 0.
    let p = [0.0, 1.0, 2.0];
    let fit = approximate_surface_control_points(1, 1, &p, &p, &[[0.75]; 9], limits(1e-9, 2, 2));
    let fit = fit.unwrap();
    assert_eq!((fit.max_residual, fit.worst), (0.0, (0, 0)));
}
