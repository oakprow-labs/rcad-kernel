//! Boundary cases of `fit_pcurve`: the request, the budget, the target of each
//! fit, the degree, points as close as `f64`s are, and the order of the errors.
//!
//! Where a threshold appears, the case at it, just under and just over are all
//! here, and a comment says whether the comparison is `<` or `<=`.

use crate::pcurve_boundaries::{OpaqueCurve, OpaqueSurface, plane, range, tol, x_line, xy_frame};
use fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, PcurveFit, PcurveLimits, StopReason,
    approximate_curve, fit_pcurve,
};
use geometry::{
    Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane, Point2, Point3,
    Surface, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, MAX_DEGREE, NurbsCurve, NurbsError, NurbsSurface};
use std::cell::Cell;

/// The samples of the first round on a curve without breaks: 8 intervals, for
/// degrees up to 8.
const INITIAL: usize = 9;

fn limits(request: f64) -> PcurveLimits {
    PcurveLimits::new(FitTolerance::new(request).unwrap())
}

fn unit_plane() -> Plane {
    plane((-10.0, 10.0), (-10.0, 10.0))
}

#[test]
fn the_limits_start_from_the_tolerance_and_each_can_be_set() {
    let start = limits(1e-3);
    assert_eq!(start.tolerance, FitTolerance::new(1e-3).unwrap());
    assert_eq!(
        (start.degree, start.max_interior_knots, start.max_samples),
        (3, 1_000, 10_000)
    );
    let set = start
        .with_degree(5)
        .with_max_interior_knots(7)
        .with_max_samples(11);
    assert_eq!(set.tolerance, start.tolerance);
    assert_eq!(
        (set.degree, set.max_interior_knots, set.max_samples),
        (5, 7, 11)
    );
}

// ---- the request against the bound ----

/// A cubic in the plane `z = 0`, with its projection as the map. The path is a
/// cubic too, so with no interior knots every request gets the same p-curve.
fn fit_cubic(request: f64, max_samples: usize) -> Result<PcurveFit, FitError> {
    let points = [(0.0, 0.0), (1.0, 2.0), (3.0, -1.0), (4.0, 1.0)];
    let curve = NurbsCurve::new(
        KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap(),
        points.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec(),
        vec![1.0; 4],
    )
    .unwrap();
    let map = |t: f64| {
        let p = curve.evaluate(t).unwrap();
        Point2::new(p.x, p.y)
    };
    let limits = limits(request)
        .with_max_interior_knots(0)
        .with_max_samples(max_samples);
    fit_pcurve(&curve, &unit_plane(), Some(&map), limits)
}

/// A bound meets a request that it equals (`<=`). A budget of 0 leaves only the
/// first round, which is always made.
#[test]
fn a_request_equal_to_the_bound_is_met() {
    let first = fit_cubic(1e30, 0).unwrap();
    let bound = first.bound;
    assert!(bound > 0.0);
    assert_eq!(first.samples, INITIAL);

    assert_eq!(fit_cubic(bound, 0).as_ref(), Ok(&first));
    assert_eq!(fit_cubic(bound.next_up(), 0).as_ref(), Ok(&first));
    let under = bound.next_down();
    assert_eq!(
        fit_cubic(under, 0),
        Err(FitError::PcurveBoundNotMet {
            bound,
            tolerance: under,
            samples: INITIAL,
        })
    );
}

/// Each piece between two breaks of the curve starts with 8 intervals.
#[test]
fn the_first_samples_are_spread_over_each_piece_of_the_curve() {
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.3, 0.9, 1.0, 1.0]).unwrap(),
        [0.0, 0.3, 0.9, 1.0]
            .map(|x| Point3::new(x, 0.0, 0.0))
            .to_vec(),
        vec![1.0; 4],
    )
    .unwrap();
    let fit = fit_pcurve(&line, &unit_plane(), Some(&along), limits(1e-3)).unwrap();
    assert_eq!(fit.samples, 3 * 8 + 1);
}

#[test]
fn the_budget_does_not_change_a_request_that_the_first_round_meets() {
    let first = fit_cubic(1e30, 0).unwrap();
    for max_samples in [INITIAL - 1, INITIAL, INITIAL + 1, 100_000] {
        assert_eq!(fit_cubic(1e30, max_samples).as_ref(), Ok(&first));
    }
}

// ---- the budget ----

/// An ellipse in a skew plane. Its path is no polynomial, so a tight request
/// takes several rounds.
fn fit_ellipse(max_samples: usize) -> Result<PcurveFit, FitError> {
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, -1.0, 0.0),
        tol(),
    )
    .unwrap();
    let ellipse = Ellipse::new(frame, 3.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let surface = Plane::new(frame, range(-5.0, 5.0), range(-5.0, 5.0), tol()).unwrap();
    let map = |t: f64| Point2::new(3.0 * t.cos(), 2.0 * t.sin());
    let limits = limits(1e-6).with_max_samples(max_samples);
    fit_pcurve(&ellipse, &surface, Some(&map), limits)
}

/// Samples up to the budget are used (`<=`), and no more.
#[test]
fn the_budget_is_refused_only_above_it() {
    let free = fit_ellipse(1_000_000).unwrap();
    assert!(free.samples > INITIAL);
    assert_eq!(fit_ellipse(free.samples).as_ref(), Ok(&free));
    assert_eq!(fit_ellipse(free.samples + 1).as_ref(), Ok(&free));
    match fit_ellipse(free.samples - 1) {
        Err(FitError::PcurveBoundNotMet { bound, samples, .. }) => {
            assert!(bound > 1e-6);
            assert!(samples < free.samples);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_budget_of_the_first_round_or_less_allows_no_other() {
    for max_samples in [0, INITIAL - 1, INITIAL] {
        match fit_ellipse(max_samples) {
            Err(FitError::PcurveBoundNotMet { samples, .. }) => assert_eq!(samples, INITIAL),
            other => panic!("{other:?}"),
        }
    }
}

// ---- an interval against the request ----

/// The line `(t, 0, 0)` over `[0, 8]` with the map `(t, slope t)`, which leaves it
/// by `slope t`. Of degree 1 and without interior knots, the p-curve is that map in
/// every round. The samples are eighths of whole numbers and `slope` is a power of
/// two, so nothing rounds, and neither shape bends. The largest error over `[a, b]`
/// is therefore `slope b`, and the bound that and the allowance for rounding.
///
/// The allowance is one number for the whole call, `32 eps` times what the points
/// are added up from. For `u` that is its largest value, 8, and `1/16` of its
/// extent, 8, since a spline of degree 1 takes one step of the 16 that 32 is for.
/// For `v` it is `slope` times the same, and for the line 8.
fn refused_drift(slope: f64, request: f64, max_samples: usize) -> (f64, usize) {
    let map = |t: f64| Point2::new(t, slope * t);
    let limits = limits(request)
        .with_degree(1)
        .with_max_interior_knots(0)
        .with_max_samples(max_samples);
    match fit_pcurve(&x_line(0.0, 8.0), &unit_plane(), Some(&map), limits) {
        Err(FitError::PcurveBoundNotMet { bound, samples, .. }) => (bound, samples),
        other => panic!("{other:?}"),
    }
}

/// An interval whose bound is the request needs no more samples, however large its own
/// error is (`>`). The bound of `[6, 7]` is `7 slope` and the allowance. At that request
/// only `[7, 8]` is cut. The budget is the first round and one more, so the two halves
/// are then too many. One ulp under it, two intervals are too many at once.
///
/// The second slope makes errors of at most `eps / 32`, under the allowance, so that
/// twice the error is not over the request anywhere. Then the bound alone decides.
#[test]
fn an_interval_whose_bound_is_exactly_the_request_is_not_cut() {
    // 32 (8.5 + 8.5 / 8 + 8), and 32 (8.5 + 8) where the share of `v` rounds away.
    for (slope, allowance) in [(0.125, 562.0), (f64::EPSILON / 256.0, 528.0)] {
        let allowance = allowance * f64::EPSILON;
        let bound = 8.0 * slope + allowance;
        let at = 7.0 * slope + allowance;
        let budget = INITIAL + 1;
        assert_eq!(refused_drift(slope, at, 0), (bound, INITIAL));
        assert_eq!(refused_drift(slope, at, budget).1, INITIAL + 1);
        assert_eq!(refused_drift(slope, at.next_up(), budget).1, INITIAL + 1);
        assert_eq!(refused_drift(slope, at.next_down(), budget).1, INITIAL);
    }
}

/// An interval whose bound is over the request gets no sample while twice its own error
/// less the allowance is not (`>`), if there is another where it is.
///
/// The edge is the parabola of the control points `(0, 6)`, `(4, 0)` and `(8, 6)`, over
/// `[0, 8]`, and the p-curve a straight line that is off it by
/// `3/16 (t - 3.5)^2 - 1/64`. All of it is dyadic, so nothing rounds. Over `[3, 4]` the
/// error found is 1/32, and the bound adds `1/8` of the second derivative, 3/8, to it.
/// That is over the request, here twice the error, at which the other 7 intervals are
/// cut. The budget is the first round and those 7. One ulp under it, 8 are too many.
#[test]
fn an_interval_whose_error_is_exactly_half_the_request_is_not_cut() {
    let edge = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0]).unwrap(),
        [(0.0, 6.0), (4.0, 0.0), (8.0, 6.0)]
            .map(|(x, y)| Point3::new(x, y, 0.0))
            .to_vec(),
        vec![1.0; 3],
    )
    .unwrap();
    let map = |t: f64| Point2::new(t, 3.71875 - 0.1875 * t);
    let budget = INITIAL + 7;
    let samples = |request| {
        let limits = limits(request)
            .with_degree(1)
            .with_max_interior_knots(0)
            .with_max_samples(budget);
        match fit_pcurve(&edge, &unit_plane(), Some(&map), limits) {
            Err(FitError::PcurveBoundNotMet { samples, .. }) => samples,
            other => panic!("{other:?}"),
        }
    };
    // 32 times 8.5 for `u`, 3.71875 + 1.5 / 16 for `v`, and 10 + 10 / 8 for the edge.
    let allowance = 754.0 * f64::EPSILON;
    let at = 2.0 * (0.03125 - allowance);
    assert_eq!(samples(at), budget);
    assert_eq!(samples(at.next_up()), budget);
    assert_eq!(samples(at.next_down()), INITIAL);
}

// ---- the target of each fit ----

/// Each fit of `(u, v)` aims at the request over 4 times the bound on
/// `|S_u| + |S_v|`: 2 on a plane, `r + 1` on a cylinder. With no interior knots
/// allowed an ellipse cannot reach it, and the error names it. More samples would
/// not mend that, so there is no second round.
#[test]
fn the_fit_of_u_v_aims_at_a_quarter_of_the_request_over_the_surface_speed() {
    let request = 1e-6;
    let target = |surface: &dyn Surface, map: &dyn Fn(f64) -> Point2| {
        let turn = ParameterRange::FULL_TURN;
        let ellipse = Ellipse::new(xy_frame(), 3.0, 2.0, turn, tol()).unwrap();
        let limits = limits(request).with_max_interior_knots(0);
        let calls = Cell::new(0);
        let counted = |t: f64| {
            calls.set(calls.get() + 1);
            map(t)
        };
        let fit = fit_pcurve(&ellipse, surface, Some(&counted), limits);
        assert_eq!(calls.get(), INITIAL);
        match fit {
            Err(FitError::ToleranceNotMet {
                reason: StopReason::KnotBudget,
                tolerance,
                ..
            }) => tolerance,
            other => panic!("{other:?}"),
        }
    };
    let on_plane = |t: f64| Point2::new(3.0 * t.cos(), 2.0 * t.sin());
    assert_eq!(target(&unit_plane(), &on_plane), request / 8.0);
    let whole = ParameterRange::FULL_TURN;
    let cylinder = Cylinder::new(xy_frame(), 10.0, whole, range(-9.0, 9.0), tol()).unwrap();
    let on_cylinder = |t: f64| Point2::new(t, 3.0 * t.cos());
    assert_eq!(target(&cylinder, &on_cylinder), request / 44.0);
}

/// Where the surface does not move at all, the target would be infinite, and
/// where it moves by 1e200 for a unit step, 0. Both are kept in range.
#[test]
fn the_target_stays_a_finite_and_positive_distance() {
    let linear = |step: f64| {
        let unit = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)];
        let net = net.map(|(u, v)| Point3::new(step * u, step * v, 0.0));
        NurbsSurface::new(unit(), unit(), net.to_vec(), vec![1.0; 4]).unwrap()
    };
    let fit = |step: f64, request: f64, path: &dyn Fn(f64) -> Point2| {
        let limits = limits(request).with_max_samples(0);
        fit_pcurve(&x_line(0.0, 1.0), &linear(step), Some(path), limits)
    };
    // Every `(u, v)` is the origin, which is 1 from the end of the line.
    let still = fit(0.0, 2.0, &|t| Point2::new(t, t * t)).unwrap();
    assert!((1.0..=2.0).contains(&still.bound), "{}", still.bound);
    assert!(matches!(
        fit(1e200, 1e-200, &|t| Point2::new(0.5, (3.0 * t).sin().abs())),
        Err(FitError::ToleranceNotMet { tolerance, .. }) if tolerance == f64::MIN_POSITIVE
    ));
}

// ---- where u and v are worth different lengths ----

/// The curve where a pipe of radius `other` about x cuts one of `radius` about z on
/// the upper side, fitted to an eighth of `request`, and the cylinder. Its height
/// bends sharply where the two come to touch.
fn cut_of_two_pipes(radius: f64, other: f64, request: f64) -> (NurbsCurve, Cylinder) {
    let at = |t: f64| {
        let high = (other * other - (radius * t.sin()).powi(2)).sqrt();
        Point3::new(radius * t.cos(), radius * t.sin(), high)
    };
    let turn = std::f64::consts::TAU;
    let samples: Vec<f64> = (0..=2000).map(|i| turn * f64::from(i) / 2000.0).collect();
    let points: Vec<Point3> = samples.iter().map(|&t| at(t)).collect();
    let end = |position| EndCondition::Fixed {
        position,
        derivatives: &[],
    };
    let limits = ApproximationLimits {
        tolerance: FitTolerance::new(request / 8.0).unwrap(),
        max_interior_knots: 1000,
    };
    let (first, last) = (end(points[0]), end(points[2000]));
    let fit = approximate_curve(3, &samples, &points, first, last, limits).unwrap();
    let heights = range(0.0, other + 1.0);
    let whole = ParameterRange::FULL_TURN;
    let cylinder = Cylinder::new(xy_frame(), radius, whole, heights, tol()).unwrap();
    (fit.curve, cylinder)
}

/// On a wide cylinder a radian is far longer than a millimetre, and one figure
/// for both asks `v` far more closely than `u`. Where that runs out of knots,
/// each is fitted to the length it covers.
#[test]
fn a_fit_that_runs_out_of_knots_in_u_v_is_made_in_lengths() {
    let request = 1e-5;
    let (curve, cylinder) = cut_of_two_pipes(300.0, 300.3, request);
    let fit = fit_pcurve(&curve, &cylinder, None, limits(request)).unwrap();
    assert!(fit.bound <= request, "{}", fit.bound);
}

/// The same where it runs out of samples: the most that are allowed are too few
/// for one figure and enough for lengths.
#[test]
fn a_fit_that_runs_out_of_samples_in_u_v_is_made_in_lengths() {
    let request = 1e-5;
    let (curve, cylinder) = cut_of_two_pipes(60.0, 60.1, request);
    // The first round takes 2,105 samples.
    let most = 3000;
    let few = limits(request).with_max_samples(most);
    let fit = fit_pcurve(&curve, &cylinder, None, few).unwrap();
    assert!(fit.bound <= request, "{}", fit.bound);
    assert!(fit.samples <= most, "{}", fit.samples);
}

// ---- points as close as f64s are ----

/// Nine `f64`s next to each other near 1e6 leave no room for more samples, and of
/// five, no more than five are samples. The allowance there is about 1.4e-8, so
/// 1e-8 cannot be met, and it is not the budget that stops it.
#[test]
fn samples_with_no_f64_between_them_are_not_cut() {
    let start = 1e6_f64;
    let ulp = start.next_up() - start;
    let fine = Tolerance::new(1e-10, 1e-11).unwrap();
    let (origin, along) = (Point3::new(0.0, 0.0, 0.0), Vector3::new(1.0, 0.0, 0.0));
    let surface = plane((0.0, 2e6), (-1.0, 1.0));
    let map = |t: f64| Point2::new(t, 0.0);
    for (steps, count) in [(8.0, 9), (4.0, 5)] {
        let line = Line::new(origin, along, range(start, start + steps * ulp), fine).unwrap();
        match fit_pcurve(&line, &surface, Some(&map), limits(1e-8)) {
            Err(FitError::PcurveBoundNotMet { bound, samples, .. }) => {
                assert!((1.4e-8..1.5e-8).contains(&bound), "{bound}");
                assert_eq!(samples, count);
            }
            other => panic!("{other:?}"),
        }
    }
}

/// The exact p-curve crosses a break of the surface, and the bound beside it is
/// `h`, from two shapes of speed 1. The curve's parameter is near 1e6, where
/// `h` is not under 1.2e-10, and that is where the bound stops. The shapes are
/// near the origin, so the allowance is far smaller.
#[test]
fn a_bound_beside_a_break_stops_where_no_f64_is_left() {
    let start = 1e6_f64;
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![start, start, start + 1.0, start + 1.0]).unwrap(),
        vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        vec![1.0; 2],
    )
    .unwrap();
    let net = [0.0, 0.5, 1.0].map(|x| [0.0, 1.0].map(|y| Point3::new(x, y, 0.0)));
    let surface = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        net.concat(),
        vec![1.0; 6],
    )
    .unwrap();
    let map = |t: f64| Point2::new(t - start, 0.0);
    let limits = limits(1e-3).with_degree(1);
    let fit = fit_pcurve(&line, &surface, Some(&map), limits).unwrap();
    let ulp = start.next_up() - start;
    assert!(
        ulp < fit.bound && fit.bound < 1.01 * ulp,
        "{} against {ulp}",
        fit.bound
    );
}

// ---- the errors ----

/// `(t, 0, 0)` over `[0, 8]` in a plane, or shapes that `fit` does not know.
fn fit_line(
    known: (bool, bool),
    degree: usize,
    map: Option<&dyn Fn(f64) -> Point2>,
) -> Result<PcurveFit, FitError> {
    let (line, plane) = (x_line(0.0, 8.0), unit_plane());
    let (other_line, other_plane) = (OpaqueCurve(line), OpaqueSurface(plane));
    let curve: &dyn Curve = if known.0 { &line } else { &other_line };
    let surface: &dyn Surface = if known.1 { &plane } else { &other_plane };
    fit_pcurve(curve, surface, map, limits(1e-6).with_degree(degree))
}

fn along(t: f64) -> Point2 {
    Point2::new(t, 0.0)
}

/// The square of the plane `z = 0` between 0 and 1, as a spline.
fn unit_square() -> NurbsSurface {
    let unit = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)];
    let net = net.map(|(u, v)| Point3::new(u, v, 0.0)).to_vec();
    NurbsSurface::new(unit(), unit(), net, vec![1.0; 4]).unwrap()
}

#[test]
fn degrees_from_1_to_the_most_a_spline_may_have_are_accepted() {
    for degree in [1, 2, 7, 8, 9, MAX_DEGREE] {
        let fit = fit_line((true, true), degree, Some(&along)).unwrap();
        assert_eq!(fit.curve.degree(), degree);
        // 8 intervals, or as many as the degree if that is more.
        assert_eq!(fit.samples, degree.max(8) + 1);
    }
    for degree in [0, MAX_DEGREE + 1] {
        assert_eq!(
            fit_line((true, true), degree, Some(&along)),
            Err(NurbsError::InvalidDegree { degree }.into())
        );
    }
}

/// Each error with everything after it wrong too: the degree, the curve, the
/// surface, the map.
#[test]
fn the_errors_come_in_order() {
    let nowhere = |_: f64| Point2::new(f64::NAN, f64::NAN);
    let nowhere: &dyn Fn(f64) -> Point2 = &nowhere;
    for map in [None, Some(nowhere)] {
        assert_eq!(
            fit_line((false, false), 0, map),
            Err(NurbsError::InvalidDegree { degree: 0 }.into())
        );
        let neither = fit_line((false, false), 3, map);
        assert_eq!(neither, Err(FitError::UnsupportedCurve));
        let curve_only = fit_line((true, false), 3, map);
        assert_eq!(curve_only, Err(FitError::UnsupportedSurface));
    }
    // A plane needs no map, so this is on a spline.
    let line = x_line(0.0, 8.0);
    let no_map = |degree| {
        fit_pcurve(
            &line,
            &unit_square(),
            None,
            limits(1e-6).with_degree(degree),
        )
    };
    assert_eq!(no_map(3), Err(FitError::NoParameterMap));
    assert_eq!(
        no_map(0),
        Err(NurbsError::InvalidDegree { degree: 0 }.into())
    );
    let not_finite = fit_line((true, true), 3, Some(nowhere));
    assert_eq!(not_finite, Err(FitError::NonFinitePoint { index: 0 }));
}

/// The samples of the first round are the whole numbers from 0 to 8.
#[test]
fn the_first_point_of_the_map_that_is_not_finite_is_named() {
    for first in [0_u8, 1, 3, 7, 8] {
        for bad in [
            Point2::new(f64::NAN, 0.0),
            Point2::new(0.0, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NAN),
        ] {
            let map = |t: f64| if t < f64::from(first) { along(t) } else { bad };
            let index = usize::from(first);
            assert_eq!(
                fit_line((true, true), 3, Some(&map)),
                Err(FitError::NonFinitePoint { index })
            );
        }
    }
}

#[test]
fn a_map_that_leaves_the_surface_is_a_geometry_error() {
    let outside = |t: f64| Point2::new(t, 11.0);
    assert_eq!(
        fit_line((true, true), 3, Some(&outside)),
        Err(FitError::Geometry(GeometryError::ParameterOutOfDomain {
            parameter: 11.0,
            domain: range(-10.0, 10.0),
        }))
    );
}

#[test]
fn the_messages_of_the_errors_of_a_fit_name_the_fault() {
    let not_met = FitError::PcurveBoundNotMet {
        bound: 0.5,
        tolerance: 0.25,
        samples: 9,
    };
    for (error, text) in [
        (
            FitError::NoParameterMap,
            "no map from the curve's parameter to (u, v) was given, and none is known \
             for this surface",
        ),
        (
            not_met,
            "with 9 samples the bound on the p-curve's 3D error is 0.5, over the \
             tolerance 0.25",
        ),
    ] {
        assert_eq!(error.to_string(), text);
    }
}
