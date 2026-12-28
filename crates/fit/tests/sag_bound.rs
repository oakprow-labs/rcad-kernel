//! Behavioural tests for the bound on how far a curve strays from the straight
//! lines between its data points.
//!
//! Expected values were worked in exact rationals: the control points of each
//! Bezier piece were found by solving for its Bernstein coefficients.

use geometry::{Point2, Point3};
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};
use rcad_fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, approximate_curve_2d,
    curve_sag_bound, curve_sag_bound_2d,
};

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn plane(p: &[[f64; 2]]) -> Vec<Point2> {
    p.iter().map(|&[u, v]| Point2::new(u, v)).collect()
}

fn curve2(knots: &[f64], control: &[[f64; 2]], weights: &[f64]) -> NurbsCurve2 {
    let knots = KnotVector::new(knots.len() - control.len() - 1, knots.to_vec()).unwrap();
    NurbsCurve2::new(knots, plane(control), weights.to_vec()).unwrap()
}

const ONE_SPAN: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

/// `(2t, 4t(1 - t))`.
fn parabola() -> NurbsCurve2 {
    curve2(&ONE_SPAN, &[[0.0, 0.0], [1.0, 2.0], [2.0, 0.0]], &[1.0; 3])
}

#[test]
fn a_parabola_against_one_chord_and_against_two() {
    // One chord on the axis: the middle control point is 2 away.
    let ends = plane(&[[0.0, 0.0], [2.0, 0.0]]);
    assert_eq!(curve_sag_bound_2d(&parabola(), &[0.0, 1.0], &ends), Ok(2.0));
    // Split at 1/2 through (1, 1), the halves have control points (0,0),
    // (1/2,1), (1,1) and (1,1), (3/2,1), (2,0). The middle ones are
    // 1/(2 sqrt 2) from the chords. The curve itself is half as far.
    let rows = plane(&[[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]]);
    let two = curve_sag_bound_2d(&parabola(), &[0.0, 0.5, 1.0], &rows).unwrap();
    assert!(close(two, 0.125f64.sqrt(), 1e-15));
}

#[test]
fn a_cubic_with_a_knot_inside_an_interval() {
    let curve = curve2(
        &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0], [1.0, 3.0], [2.0, -1.0], [3.0, 2.0], [4.0, 0.0]],
        &[1.0; 5],
    );
    let cases: [(&[f64], f64); 3] = [
        (&[0.0, 0.25, 0.5, 0.75, 1.0], 0.495_280_569_996_511_4),
        (&[0.0, 0.3, 0.8, 1.0], 0.794_079_167_899_901_2),
        (&[0.0, 1.0], 3.0),
    ];
    for (t, want) in cases {
        let rows: Vec<Point2> = t.iter().map(|&x| curve.point_at(x).unwrap()).collect();
        let got = curve_sag_bound_2d(&curve, t, &rows).unwrap();
        assert!(close(got, want, 1e-13), "{t:?}: {got} vs {want}");
    }
}

#[test]
fn weights_count() {
    // A quarter circle. Halved, its middle control points are (1, tan 22.5°)
    // and the mirror image, tan 22.5° * sin 22.5° from the chords. Taken
    // without the weights they would be elsewhere.
    let w = 0.5f64.sqrt();
    let arc = curve2(
        &ONE_SPAN,
        &[[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        &[1.0, w, 1.0],
    );
    let rows = plane(&[[1.0, 0.0], [w, w], [0.0, 1.0]]);
    let got = curve_sag_bound_2d(&arc, &[0.0, 0.5, 1.0], &rows).unwrap();
    let eighth = std::f64::consts::PI / 8.0;
    assert!(close(got, eighth.tan() * eighth.sin(), 1e-15));
    // All weights times 4 is the same curve.
    let scaled = curve2(
        &ONE_SPAN,
        &[[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        &[4.0, 4.0 * w, 4.0],
    );
    assert_eq!(
        curve_sag_bound_2d(&scaled, &[0.0, 0.5, 1.0], &rows),
        Ok(got)
    );
    // The same arc in space.
    let lift = |p: &Point2| Point3::new(p.u, p.v, 0.0);
    let in_space = NurbsCurve::new(
        arc.knots().clone(),
        arc.control_points().iter().map(lift).collect(),
        arc.weights().to_vec(),
    )
    .unwrap();
    let rows: Vec<Point3> = rows.iter().map(lift).collect();
    assert_eq!(curve_sag_bound(&in_space, &[0.0, 0.5, 1.0], &rows), Ok(got));
}

/// The smallest and the largest power of two that a weight can be.
const TINY: f64 = 5e-324;
const HUGE: f64 = 8.98846567431158e307;

/// The bound for the control points of [`parabola`] with these weights, with
/// both rows at the origin: how far the control points of the piece are from it.
fn bound_from_origin(weights: [f64; 3], t: [f64; 2]) -> f64 {
    let curve = curve2(&ONE_SPAN, &[[0.0, 0.0], [1.0, 2.0], [2.0, 0.0]], &weights);
    curve_sag_bound_2d(&curve, &t, &plane(&[[0.0, 0.0]; 2])).unwrap()
}

#[test]
fn weights_in_one_proportion_give_one_bound_whatever_their_size() {
    for (t, equal, rising) in [
        ([0.0, 0.25], 0.9013878188659973, 1.25),
        ([0.0, 0.5], std::f64::consts::SQRT_2, 1.6007810593582121),
    ] {
        for (weights, want) in [([1.0, 1.0, 1.0], equal), ([1.0, 2.0, 3.0], rising)] {
            let got = bound_from_origin(weights, t);
            assert!(close(got, want, 1e-15), "{got} vs {want}");
            // TINY is below the normal numbers, 2^-1022 the first of them.
            for size in [TINY, f64::MIN_POSITIVE / 2.0, f64::MIN_POSITIVE, HUGE / 2.0] {
                assert_eq!(bound_from_origin(weights.map(|w| w * size), t), got);
            }
        }
    }
}

#[test]
fn weights_may_be_as_far_apart_as_they_can_be() {
    let root5 = 5f64.sqrt();
    for (weights, t, want) in [
        ([TINY, 3.0, 3.0], [0.0, 0.25], root5),
        ([TINY, 3.0, 3.0], [0.25, 1.0], 2.060315014550851),
        ([TINY, 1.0, HUGE], [0.0, 0.5], root5),
        ([HUGE, TINY, HUGE], [0.0, 0.25], 0.2),
        ([HUGE, TINY, HUGE], [0.0, 0.5], 1.0),
        ([HUGE, TINY, TINY], [0.0, 0.5], 0.0),
        // The last place before the end, where the two large weights have
        // next to no say.
        (
            [HUGE, 1.0, TINY],
            [0.0, 1.0f64.next_down()],
            4.4814566913343335e-292,
        ),
        ([HUGE, 1.0, TINY], [0.25, 1.0], root5),
    ] {
        let got = bound_from_origin(weights, t);
        assert!(
            close(got, want, 1e-15 * want),
            "{weights:?} {t:?}: {got} vs {want}"
        );
    }
}

#[test]
fn a_large_weight_counts_just_before_its_knot() {
    // One step before 3, the first point has a share of 2^-51 / 3 without
    // weights, and 2 / (2 + 3) with a weight of 2^52. A blend that starts
    // from 1 - t/3 has no digits left for it.
    let line = curve2(
        &[0.0, 0.0, 3.0, 3.0],
        &[[0.0, 0.0], [1.0, 0.0]],
        &[2f64.powi(52), 1.0],
    );
    let rows = plane(&[[1.0, 0.0]; 2]);
    let got = curve_sag_bound_2d(&line, &[3f64.next_down(), 3.0], &rows).unwrap();
    assert!(close(got, 0.4, 1e-15), "{got}");
}

#[test]
fn a_tiny_share_of_a_distant_point_is_not_lost() {
    // Halfway along a line from the origin, with weight HUGE, to a point HUGE
    // away, with weight w, the curve is at HUGE * w / (HUGE + w), which is w
    // to rounding. The share w / HUGE is 2^-1021, 2^-1022 (the smallest normal
    // number) and 2^-1023, then around 2^-1074 (the smallest number) and
    // twice 2^-1022, and at last as small as weights can make it.
    let root = 2f64.powi(-500);
    let shares = [4.0, 2.0, 1.0]
        .into_iter()
        .chain([2f64.powi(-50), 2f64.powi(-51), 2f64.powi(-52)])
        .chain([2f64.powi(-20), 2f64.powi(-21), 2f64.powi(-22)].map(|x| x * root * root))
        .chain([2.0 * TINY, TINY]);
    let origin = [0.0, 0.0];
    for w in shares {
        for (control, weights, t) in [
            ([origin, [HUGE, 0.0]], [HUGE, w], [0.0, 0.5]),
            ([[0.0, HUGE], origin], [w, HUGE], [0.5, 1.0]),
        ] {
            let line = curve2(&[0.0, 0.0, 1.0, 1.0], &control, &weights);
            let got = curve_sag_bound_2d(&line, &t, &plane(&[origin; 2]));
            assert_eq!(got, Ok(w), "{w:e}");
        }
    }
}

#[test]
fn a_chord_ends_at_its_points() {
    // The line through both rows holds the whole curve, but the segment does
    // not: the curve runs on to (2, 0).
    let line = curve2(&ONE_SPAN, &[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], &[1.0; 3]);
    let rows = plane(&[[0.0, 0.0], [0.5, 0.0]]);
    assert_eq!(curve_sag_bound_2d(&line, &[0.0, 1.0], &rows), Ok(1.5));
    // Nor does it reach back beyond its first point: the curve starts 1.5
    // before it.
    let rows = plane(&[[1.5, 0.0], [2.0, 0.0]]);
    assert_eq!(curve_sag_bound_2d(&line, &[0.0, 1.0], &rows), Ok(1.5));
    // A segment without length is a point.
    let rows = plane(&[[0.0, 0.0], [0.0, 0.0]]);
    assert_eq!(curve_sag_bound_2d(&line, &[0.0, 1.0], &rows), Ok(2.0));
}

#[test]
fn a_straight_curve_has_no_sag() {
    let line = curve2(&ONE_SPAN, &[[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]], &[1.0; 3]);
    let rows = plane(&[[0.0, 0.0], [0.5, 0.5], [2.0, 2.0]]);
    let got = curve_sag_bound_2d(&line, &[0.0, 0.25, 1.0], &rows).unwrap();
    assert!(got <= 1e-15);
}

#[test]
fn rows_at_one_parameter_count_as_their_mean() {
    // (1, 0) and (1, 2) at t = 1/2 count as (1, 1).
    let rows = plane(&[[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [2.0, 0.0]]);
    let got = curve_sag_bound_2d(&parabola(), &[0.0, 0.5, 0.5, 1.0], &rows).unwrap();
    assert!(close(got, 0.125f64.sqrt(), 1e-15));
}

#[test]
fn space_agrees_with_the_plane_whatever_the_axes() {
    let rows = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let t = [0.0, 0.5, 1.0];
    let flat = curve_sag_bound_2d(&parabola(), &t, &plane(&rows)).unwrap();
    let places: [fn([f64; 2]) -> Point3; 3] = [
        |[x, y]| Point3::new(x, y, 1.0),
        |[x, y]| Point3::new(1.0, x, y),
        |[x, y]| Point3::new(y, 1.0, x),
    ];
    for place in places {
        let control = [[0.0, 0.0], [1.0, 2.0], [2.0, 0.0]].map(place).to_vec();
        let knots = KnotVector::new(2, ONE_SPAN.to_vec()).unwrap();
        let curve = NurbsCurve::new(knots, control, vec![1.0; 3]).unwrap();
        let got = curve_sag_bound(&curve, &t, &rows.map(place)).unwrap();
        assert!(close(got, flat, 1e-15));
    }
}

fn distance_to_segment(q: Point2, a: Point2, b: Point2) -> f64 {
    let (u, v) = (b.u - a.u, b.v - a.v);
    let foot = (((q.u - a.u) * u + (q.v - a.v) * v) / (u * u + v * v)).clamp(0.0, 1.0);
    (q.u - a.u - foot * u).hypot(q.v - a.v - foot * v)
}

#[test]
fn the_bound_holds_at_every_sample_and_is_not_far_off() {
    // A zigzag followed loosely, and half a circle followed closely.
    let zigzag: Vec<Point2> = (0..21)
        .map(|i| {
            let step = if i % 4 < 2 { 0.0 } else { 0.3 };
            Point2::new(i as f64 / 20.0, step + 0.01 * (i % 3) as f64)
        })
        .collect();
    let angle = |i: f64| std::f64::consts::PI * i / 20.0;
    let circle: Vec<Point2> = (0..21)
        .map(|i| Point2::new(angle(i as f64).cos(), angle(i as f64).sin()))
        .collect();
    let t: Vec<f64> = (0..21).map(|i| i as f64 / 20.0).collect();
    for (points, tolerance) in [(&zigzag, 0.1), (&circle, 1e-4)] {
        for degree in [1, 2, 3, 5] {
            let limits = ApproximationLimits {
                tolerance: FitTolerance::new(tolerance).unwrap(),
                max_interior_knots: 19,
            };
            let (start, end) = (EndCondition::Free, EndCondition::Free);
            let fit = approximate_curve_2d(degree, &t, points, start, end, limits).unwrap();
            let bound = curve_sag_bound_2d(&fit.curve, &t, points).unwrap();
            let mut worst = 0.0f64;
            for i in 0..20 {
                for s in 0..=200 {
                    let at = t[i] + (t[i + 1] - t[i]) * s as f64 / 200.0;
                    let q = fit.curve.point_at(at).unwrap();
                    worst = worst.max(distance_to_segment(q, points[i], points[i + 1]));
                }
            }
            assert!(worst <= bound + 1e-14, "{worst} above {bound}");
            assert!(bound <= 2.1 * worst + 1e-14, "{bound} against {worst}");
        }
    }
}

#[test]
fn with_the_sources_own_sag_it_bounds_the_distance_to_the_source() {
    // Data on a unit circle: the circle is within 1 - cos(half a step) of the
    // chords, so the curve is within the bound plus that of the circle.
    let step = std::f64::consts::PI / 20.0;
    let t: Vec<f64> = (0..21).map(|i| i as f64 * step).collect();
    let points: Vec<Point2> = t.iter().map(|a| Point2::new(a.cos(), a.sin())).collect();
    let limits = ApproximationLimits {
        tolerance: FitTolerance::new(1e-3).unwrap(),
        max_interior_knots: 10,
    };
    let (start, end) = (EndCondition::Free, EndCondition::Free);
    let fit = approximate_curve_2d(3, &t, &points, start, end, limits).unwrap();
    let claim = curve_sag_bound_2d(&fit.curve, &t, &points).unwrap() + 1.0 - (step / 2.0).cos();
    for i in 0..=4000 {
        let q = fit.curve.point_at(t[20] * i as f64 / 4000.0).unwrap();
        assert!((q.u.hypot(q.v) - 1.0).abs() <= claim);
    }
}

#[test]
fn size_does_not_matter() {
    // A power of two scales every step exactly, until squares would leave
    // the range of an f64.
    let rows = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let control = [[0.0, 0.0], [1.0, 2.0], [2.0, 0.0]];
    let t = [0.0, 0.5, 1.0];
    let bound = |scale: f64| {
        let scaled = |p: [[f64; 2]; 3]| p.map(|q| q.map(|x| x * scale));
        let curve = curve2(&ONE_SPAN, &scaled(control), &[1.0; 3]);
        curve_sag_bound_2d(&curve, &t, &plane(&scaled(rows))).unwrap() / scale
    };
    let want = bound(1.0);
    for scale in [2f64.powi(900), 2f64.powi(-900)] {
        assert_eq!(bound(scale), want);
    }
}

#[test]
fn arguments_are_checked_in_order() {
    let curve = parabola();
    let rows = plane(&[[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]]);
    let nan = plane(&[[0.0, 0.0], [1.0, f64::NAN], [2.0, 0.0]]);
    let run = |t: &[f64], rows: &[Point2]| curve_sag_bound_2d(&curve, t, rows).unwrap_err();
    // 1. Counts, ahead of the parameters.
    assert_eq!(
        run(&[0.0, 0.5, 2.0], &rows[..2]),
        FitError::PointCountMismatch {
            parameters: 3,
            points: 2
        }
    );
    // 2. Parameters, in the domain and sorted, ahead of how many differ.
    let late = 1.0f64.next_up();
    assert_eq!(
        run(&[late, late, late], &rows),
        FitError::ParameterOutOfDomain {
            index: 0,
            parameter: late
        }
    );
    assert_eq!(
        run(&[0.0, 1.0, 0.5], &nan),
        FitError::ParametersNotSorted { index: 2 }
    );
    // 3. Two different ones at least, ahead of the rows.
    assert_eq!(run(&[0.5; 3], &nan), FitError::TooFewPoints { count: 1 });
    assert_eq!(run(&[], &[]), FitError::TooFewPoints { count: 0 });
    // Any two will do: they need not be the ends of the domain.
    assert!(curve_sag_bound_2d(&curve, &[0.5, 0.5f64.next_up(), 0.75], &rows).is_ok());
    // 4. A row that is not finite, then a value on the way that is not.
    assert_eq!(
        run(&[0.0, 0.5, 1.0], &nan),
        FitError::NonFinitePoint { index: 1 }
    );
    let huge = plane(&[[-f64::MAX, 0.0], [f64::MAX, 0.0], [0.0, 0.0]]);
    assert_eq!(run(&[0.0, 0.5, 1.0], &huge), FitError::Overflow);
}

#[test]
fn every_piece_of_an_interval_counts() {
    // A polyline (0,0) (1,0) (2,5) (3,0) with knots inside the interval of the
    // only chord. The first piece lies on the chord; the peak is in the second.
    let polyline = curve2(
        &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
        &[[0.0, 0.0], [1.0, 0.0], [2.0, 5.0], [3.0, 0.0]],
        &[1.0; 4],
    );
    let rows = plane(&[[0.0, 0.0], [3.0, 0.0]]);
    assert_eq!(curve_sag_bound_2d(&polyline, &[0.0, 3.0], &rows), Ok(5.0));
}
