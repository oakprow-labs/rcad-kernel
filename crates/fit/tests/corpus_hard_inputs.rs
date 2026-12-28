//! The hard-input corpus for fitting: uneven spacing, near-duplicates and
//! near-cusps, in curves and in surfaces.
//!
//! Every case states its right answer, worked out from how the input was built
//! and not from the fit, and checks it. Where a method has a documented limit,
//! the case also records what the method does there, so that a change shows up
//! here, and shows the way round the limit or says that there is none. Numbers
//! were worked again apart from this crate, in exact rationals or in decimals of
//! 50 digits, except rank ratios and counts of knots. One called a closed form
//! was worked by hand. Where one comes from sampling or a cancellation, the
//! tolerance of its check says so. A changed recorded answer is a finding to
//! look at, not a test to loosen.

use crate::local_interpolation::assert_promises;
use geometry::{Curve, GeometryError, Point3, Surface, Vector3};
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, ParameterFault, Parameterization,
    RANK_RATIO_MIN, StopReason, SurfaceApproximation, SurfaceLimits, approximate_curve,
    approximate_surface, curve_sag_bound, grid_parameters, interpolate_curve,
    interpolate_curve_local, least_squares_surface, least_squares_surface_control_points,
};

fn knots(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn limits(tolerance: f64) -> ApproximationLimits {
    ApproximationLimits {
        tolerance: FitTolerance::new(tolerance).unwrap(),
        max_interior_knots: 60,
    }
}

fn xy(points: &[(f64, f64)]) -> Vec<Point3> {
    points
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect()
}

/// Where the curve is in `y` and in `x`, over 20001 places: the extremes,
/// good to about 1e-8 for these curves.
fn extent(curve: &NurbsCurve) -> ([f64; 2], [f64; 2]) {
    extent_over(curve, (0..=20000).map(|i| f64::from(i) / 20000.0))
}

// ---- C1: uneven spacing, curves ----

#[test]
fn c1_uneven_spacing_overshoots_whatever_the_exponent() {
    // Four points 0.001 apart on y = 0, then two far ones rising to (1, 1).
    // Right: from each point to the next a curve that only moves forward along
    // the line between them, and stays within a quarter of their distance from
    // it. The local curve does that, in the next test. To stay in the range of
    // the points, here 0 <= y <= 1, is more than a curve can promise for all
    // points: at the tip of the hairpin of case C3 it would have to stop.
    // Current: `interpolate_curve` is smooth, and promises no more than to pass
    // through every point. With all three parameterizations it leaves the band:
    // all three dip under 0, by most with uniform parameters and least with
    // chord length, and the last two also rise above 1. With uniform parameters
    // it backs up to x = -0.037, and with the default ones it goes on to
    // x = 1.0139, past the last point, and turns back. These two were worked
    // apart from the crate in decimals of 50 digits; where x stays from 0 to 1,
    // its extremes are the end points.
    let points = rising(0.0);
    // (exponent, lowest y, highest y, lowest x, highest x)
    let recorded = [
        (0.0, -4.005480566406244e-2, 1.0, -3.707919487107808e-2, 1.0),
        (
            0.5,
            -1.033748378455175e-5,
            1.0189768324340025,
            0.0,
            1.0138634683105795,
        ),
        (1.0, -6.102430067094788e-10, 1.024870184314004, 0.0, 1.0),
    ];
    for (exponent, low, high, left, right) in recorded {
        let t = Parameterization::new(exponent)
            .unwrap()
            .parameters(&points)
            .unwrap();
        let curve = interpolate_curve(3, &t, &points, &[], &[]).unwrap();
        for (&ti, p) in t.iter().zip(&points) {
            let q = curve.point_at(ti).unwrap();
            assert!(close(q.x, p.x, 1e-12) && close(q.y, p.y, 1e-12));
        }
        let (x, y) = extent(&curve);
        assert!(
            close(y[0], low, 1e-7) && close(y[1], high, 1e-7),
            "{exponent}: {y:?}"
        );
        assert!(
            close(x[0], left, 1e-7) && close(x[1], right, 1e-7),
            "{exponent}: {x:?}"
        );
        // The finding: every one dips under 0, and the last two rise over 1.
        assert!(y[0] < 0.0 && (exponent == 0.0 || y[1] > 1.0));
    }
}

/// The points of case C1, with the fourth one raised to `y`.
fn rising(y: f64) -> Vec<Point3> {
    xy(&[
        (0.0, 0.0),
        (0.001, 0.0),
        (0.002, 0.0),
        (0.003, y),
        (0.5, 0.5),
        (1.0, 1.0),
    ])
}

fn extent_over(curve: &NurbsCurve, places: impl Iterator<Item = f64>) -> ([f64; 2], [f64; 2]) {
    let (mut x, mut y) = ([f64::MAX, f64::MIN], [f64::MAX, f64::MIN]);
    for u in places {
        let p = curve.point_at(u).unwrap();
        x = [x[0].min(p.x), x[1].max(p.x)];
        y = [y[0].min(p.y), y[1].max(p.y)];
    }
    (x, y)
}

/// 1200 places in each step between the parameters `t`, among them the half,
/// the thirds and the quarters, where the closed forms below are reached. The
/// same within twice the shortest step of each point, for turns too short to
/// show in a long step.
fn places(t: &[f64]) -> impl Iterator<Item = f64> {
    let steps = t.windows(2).map(|w| (w[0], w[1] - w[0]));
    let shortest = steps.clone().map(|(_, step)| step).fold(1.0, f64::min);
    let beside = t
        .iter()
        .flat_map(move |&u| [(u, 2.0 * shortest), (u, -2.0 * shortest)]);
    steps
        .chain(beside)
        .flat_map(|(from, step)| (0..=1200).map(move |k| from + step * f64::from(k) / 1200.0))
        .map(|u| u.clamp(0.0, 1.0))
}

fn slowest(curve: &NurbsCurve, t: &[f64]) -> f64 {
    places(t)
        .map(|u| curve.derivatives(u, 1).unwrap().get(1).unwrap().length())
        .fold(f64::MAX, f64::min)
}

/// The smooth curve through `points`, with its parameters.
fn smooth(points: &[Point3], by: Parameterization) -> Result<(NurbsCurve, Vec<f64>), FitError> {
    let t = by.parameters(points)?;
    Ok((interpolate_curve(3, &t, points, &[], &[])?, t))
}

/// The local curve through `points`, with its parameters, once it is seen to
/// give the right answer of case C1.
fn local(points: &[Point3]) -> (NurbsCurve, Vec<f64>) {
    assert_promises(points);
    let t = Parameterization::CHORD_LENGTH.parameters(points).unwrap();
    (interpolate_curve_local(points).unwrap(), t)
}

/// How much the local curve rises for each unit of length at the end of a level
/// step of length `h`, where the step `(x, y)` follows: the slope of the parabola
/// through the three points.
///
/// The level piece then dips by `h / 4` times this at its half if it is the
/// first, and by `4 h / 27` times this at two thirds if the step before it is
/// level too. Both are worked by hand from its Bezier points.
fn tangent_rise(h: f64, (x, y): (f64, f64)) -> f64 {
    let length = x.hypot(y);
    h / (h + length) * y / length
}

#[test]
fn c1_the_local_curve_moves_forward_and_barely_dips() {
    // Right, and current: `local` checks the promise on every step. In y the
    // curve does not pass 1 and dips under 0 by a closed form: 1.488286e-7, and
    // 7.352311e-6 with the fourth point raised to 1e-4. The slowest speeds were
    // worked apart from the crate.
    for (raised, bend, slow) in [
        (0.0, (0.497, 0.5), 1.306382176),
        (1e-4, (0.001, 1e-4), 1.331822728),
    ] {
        let points = rising(raised);
        let (curve, t) = local(&points);
        let (x, y) = extent_over(&curve, places(&t));
        assert!(x[0] >= -1e-12 && x[1] <= 1.0 + 1e-12, "{raised}: {x:?}");
        assert!(y[1] <= 1.0, "{raised}: {y:?}");
        let dip = 4.0 * 0.001 / 27.0 * tangent_rise(0.001, bend);
        assert!(close(y[0], -dip, 1e-9 * dip), "{raised}: {y:?}");
        assert!(close(slowest(&curve, &t), slow, 1e-6), "{raised}");
    }
}

#[test]
fn c1_a_small_rise_makes_the_smooth_curve_swing() {
    // The fourth point raised to y = 1e-4. Right: as before, and the local curve
    // does it. Current: on the points as they were, the smooth curve by chord
    // length does it too. Here it swings from -1.65 to 2.14. With the default
    // parameters it goes past the last point again, to y = 1.017. All four
    // extremes were worked apart from the crate in decimals of 50 digits.
    let recorded = [
        (
            Parameterization::CHORD_LENGTH,
            -1.649174532783965,
            2.1370618285317746,
        ),
        (
            Parameterization::CENTRIPETAL,
            -4.61619519393305e-6,
            1.0165868218664386,
        ),
    ];
    for (by, low, high) in recorded {
        let (curve, _) = smooth(&rising(1e-4), by).unwrap();
        let (_, y) = extent(&curve);
        assert!(
            close(y[0], low, 1e-7) && close(y[1], high, 1e-7),
            "{by:?}: {y:?}"
        );
    }
}

#[test]
fn c1_after_one_level_step_both_curves_leave_the_range() {
    // One level step, then a steep rise. Right: the promise, which allows a dip
    // of up to a quarter of the step, 0.125. Current: both curves keep it here,
    // and both leave the range of the points: the local one by 0.0607, a closed
    // form, and the smooth one by 0.0927, worked apart from the crate.
    let points = xy(&[(0.0, 0.0), (0.5, 0.0), (0.6, 0.5), (0.7, 1.0)]);
    let (curve, t) = local(&points);
    let (_, y) = extent_over(&curve, places(&t));
    let dip = 0.5 / 4.0 * tangent_rise(0.5, (0.1, 0.5));
    assert!(
        close(dip, 0.0607, 1e-4) && close(y[0], -dip, 1e-12),
        "{y:?}"
    );
    let (curve, _) = smooth(&points, Parameterization::default()).unwrap();
    let (_, y) = extent(&curve);
    assert!(close(y[0], -9.265985007e-2, 1e-7), "{y:?}");
}

// ---- C2: near-duplicate points, curves ----

/// `(1, 0)` with a second point beside it, between two far ones.
fn pair(x: f64, y: f64) -> Vec<Point3> {
    xy(&[(0.0, 0.0), (1.0, 0.0), (1.0 + x, y), (2.0, 1.0)])
}

fn near_duplicate(gap: f64) -> Vec<Point3> {
    pair(gap, 0.0)
}

#[test]
fn c2_equal_points_have_no_parameters() {
    // Right: an error, since the curve has no way to pass through one point
    // at two parameters of its own.
    for exponent in [0.5, 1.0] {
        let p = Parameterization::new(exponent).unwrap();
        assert_eq!(
            p.parameters(&near_duplicate(0.0)),
            Err(FitError::RepeatedPoint { index: 2 })
        );
    }
}

#[test]
fn c2_points_a_hair_apart_are_fitted_by_centripetal_and_refused_by_chord_length() {
    // Right: points closer together than the model's tolerance are one point,
    // and the caller merges them before the fit. A curve through both follows
    // the direction from one to the other, which is noise between two points
    // that close, so it is not right even where it is well defined. What each
    // direction does is in the next tests. Current: with centripetal
    // parameters (steps are square roots, so the gap counts for far more) all
    // gaps down to one ulp of 1 are fitted, and the curve stays between y = 0 and
    // y = 1 but for a dip of 7.9e-5 at 1e-3. With chord length, a gap of 1e-9 is
    // fitted and a gap of 1e-13 gives parameters 4e-14 apart, and the
    // collocation matrix is refused as nearly singular: its ratio is of the
    // order of the gap. One ulp gives a ratio of about 0.
    let ulp = f64::EPSILON;
    for gap in [1e-3, 1e-9, 1e-13, ulp] {
        let points = near_duplicate(gap);
        let t = Parameterization::CENTRIPETAL.parameters(&points).unwrap();
        let curve = interpolate_curve(3, &t, &points, &[], &[]).unwrap();
        let (_, y) = extent(&curve);
        let dip = if gap == 1e-3 { -7.8817204e-5 } else { 0.0 };
        assert!(
            close(y[0], dip, 1e-9) && close(y[1], 1.0, 1e-9),
            "{gap}: {y:?}"
        );
    }
    for gap in [1e-3, 1e-9] {
        let points = near_duplicate(gap);
        let t = Parameterization::CHORD_LENGTH.parameters(&points).unwrap();
        assert!(interpolate_curve(3, &t, &points, &[], &[]).is_ok(), "{gap}");
    }
    let points = near_duplicate(1e-13);
    let t = Parameterization::CHORD_LENGTH.parameters(&points).unwrap();
    let Err(FitError::RankDeficient { ratio, column }) =
        interpolate_curve(3, &t, &points, &[], &[])
    else {
        panic!("a gap of 1e-13 was accepted");
    };
    // 6.04e-14 when written: a cancellation, so only the size is recorded.
    assert!(
        3e-14 < ratio && ratio < 1.2e-13 && ratio < RANK_RATIO_MIN,
        "{ratio}"
    );
    assert_eq!(column, 2);
    let points = near_duplicate(ulp);
    let t = Parameterization::CHORD_LENGTH.parameters(&points).unwrap();
    let Err(FitError::RankDeficient { ratio, column: 2 }) =
        interpolate_curve(3, &t, &points, &[], &[])
    else {
        panic!("a gap of one ulp was accepted");
    };
    assert!(ratio < 1e-15, "{ratio}");
}

#[test]
fn c2_merged_the_points_make_one_gentle_bend() {
    // Right, and current: the lowest is -1 / (4 (2 + sqrt 2)) = -0.0732233, a
    // closed form.
    let points = xy(&[(0.0, 0.0), (1.0, 0.0), (2.0, 1.0)]);
    let (curve, t) = local(&points);
    let (_, y) = extent_over(&curve, places(&t));
    let dip = 0.25 / (2.0 + std::f64::consts::SQRT_2);
    assert!(close(dip, tangent_rise(1.0, (1.0, 1.0)) / 4.0, 1e-16));
    assert!(close(y[0], -dip, 1e-15), "{y:?}");
}

#[test]
fn c2_a_pair_along_the_way_nearly_stops_the_centripetal_curve() {
    // The second point lies where the curve goes anyway. Current: the local
    // curve does not slow down there. Its slowest is on the last step, where its
    // velocity over 1 + sqrt 2 runs along the line through the unit directions of
    // the two long steps. That line is cos(pi / 8) from 0: a closed form, 2.2304,
    // but for the gap. The centripetal curve nearly stops, as any curve on those
    // parameters does: they give the gap a share like sqrt(gap), so its average
    // speed over the gap is like sqrt(gap) too. Its slowest was worked apart from
    // the crate.
    let closed_form = (1.0 + std::f64::consts::SQRT_2) * std::f64::consts::FRAC_PI_8.cos();
    for (gap, centripetal) in [
        (1e-3, 6.059002532e-2),
        (1e-9, 5.720335398e-5),
        (1e-13, 5.717658434e-7),
    ] {
        let points = near_duplicate(gap);
        let (curve, t) = local(&points);
        let slow = slowest(&curve, &t);
        assert!(close(slow, closed_form, gap + 1e-6), "{gap}: {slow}");
        let (curve, t) = smooth(&points, Parameterization::CENTRIPETAL).unwrap();
        let slow = slowest(&curve, &t);
        assert!(
            close(slow, centripetal, 1e-2 * centripetal),
            "{gap}: {slow}"
        );
    }
}

#[test]
fn c2_a_pair_across_the_way_bends_the_curve() {
    // The second point lies above the first. Current: the local curve heads up
    // at the first, so it dips by 1 / (4 (1 + gap)) before it: a closed form, and
    // the whole quarter as the gap goes to 0. The smooth curve by chord length
    // dips by more, where it is not refused, and the centripetal one by less
    // than the gap. These two were worked apart from the crate.
    for (gap, centripetal, chord) in [
        (1e-3, -3.964545932e-4, Some(-0.3153886926)),
        (1e-9, -3.547914114e-10, Some(-0.3155651545)),
        (1e-13, -3.547511917e-14, None),
    ] {
        let points = pair(0.0, gap);
        let (curve, t) = local(&points);
        let (_, y) = extent_over(&curve, places(&t));
        assert!(close(y[0], -0.25 / (1.0 + gap), 1e-12), "{gap}: {y:?}");
        let (curve, t) = smooth(&points, Parameterization::CENTRIPETAL).unwrap();
        let (_, y) = extent_over(&curve, places(&t));
        assert!(close(y[0], centripetal, 1e-3 * gap + 1e-15), "{gap}: {y:?}");
        match (smooth(&points, Parameterization::CHORD_LENGTH), chord) {
            (Ok((curve, _)), Some(low)) => {
                let (_, y) = extent(&curve);
                assert!(close(y[0], low, 1e-7), "{gap}: {y:?}");
            }
            (Err(FitError::RankDeficient { column: 2, .. }), None) => {}
            (other, _) => panic!("{gap}: {other:?}"),
        }
    }
}

#[test]
fn c2_a_pair_back_along_the_way_stops_the_local_curve() {
    // The second point lies behind the first, so the points turn exactly back at
    // the first, and the local curve stops there. The 0 is a closed form.
    for gap in [1e-3, 1e-9, 1e-13] {
        let (curve, t) = local(&near_duplicate(-gap));
        let slow = slowest(&curve, &t);
        assert!(slow <= 1e-12, "{gap}: {slow}");
    }
}

#[test]
fn c2_a_doubled_point_on_a_circle_spoils_both_curves_until_it_is_merged() {
    // Half a unit circle in 16 steps, with a second point 1e-5 from the middle
    // one, in 200 directions. Right: the circle, to what 16 steps can give.
    // Current, worked apart from the crate: at worst the local curve is off by
    // 3.06e-2 and the centripetal one by 4.62e-3. With the pair merged both are
    // off by less than 4.7e-5.
    let circle: Vec<Point3> = (0..=16)
        .map(|k| std::f64::consts::PI * f64::from(k) / 16.0)
        .map(|a| Point3::new(a.cos(), a.sin(), 0.0))
        .collect();
    let off = |points: &[Point3]| {
        let worst = |(curve, t): (NurbsCurve, Vec<f64>)| {
            t.windows(2)
                .flat_map(|w| (0..=150).map(|k| w[0] + (w[1] - w[0]) * f64::from(k) / 150.0))
                .map(|u| curve.point_at(u.min(1.0)).unwrap())
                .map(|p| (p.x.hypot(p.y) - 1.0).abs())
                .fold(0.0, f64::max)
        };
        [
            worst(local(points)),
            worst(smooth(points, Parameterization::CENTRIPETAL).unwrap()),
        ]
    };
    let mut most = [0.0f64; 2];
    for k in 0..200 {
        let a = std::f64::consts::TAU * f64::from(k) / 200.0;
        let mut doubled = circle.clone();
        doubled.insert(9, circle[8] + Vector3::new(a.cos(), a.sin(), 0.0) * 1e-5);
        let [by_local, by_centripetal] = off(&doubled);
        most = [most[0].max(by_local), most[1].max(by_centripetal)];
    }
    assert!(
        close(most[0], 3.0586982e-2, 3e-6) && close(most[1], 4.6226507e-3, 1e-6),
        "{most:?}"
    );
    assert!(off(&circle).iter().all(|&d| d < 4.7e-5));
}

// ---- C3: near-cusps, curves ----

fn hairpin(h: f64) -> Vec<Point3> {
    xy(&[(0.0, 0.0), (1.0, 0.0), (0.0, h), (-1.0, h)])
}

#[test]
fn c3_a_hairpin_overshoots_its_turn_by_a_fixed_fraction() {
    // (0,0) to (1,0), then back to (0,h) and on to (-1,h): a turn of nearly
    // 180 degrees at (1, 0). Right: what case C1 asks for, and the local curve
    // does it in the next test. Staying within x <= 1 and the data's y range
    // [0, h] is too much to ask: x would be greatest and y least at (1, 0), so
    // both derivatives would be 0 and the curve would stop there. Current: the
    // cubic through the four points goes 2.6% past x = 1 and 25% of h below 0 and
    // above h for every h from 0.1 to 1e-6. The overshoot does not shrink with
    // the hairpin; it scales with it, which is the finding.
    let recorded = [
        (1e-1, 1.0259559773912417, -2.5087486962306754e-2),
        (1e-3, 1.0264004308658707, -2.517126374031114e-4),
        (1e-6, 1.02640047573433, -2.5171272172854055e-7),
    ];
    for (h, x_max, y_min) in recorded {
        let (curve, _) = smooth(&hairpin(h), Parameterization::default()).unwrap();
        let (x, y) = extent(&curve);
        assert!(close(x[1], x_max, 1e-7), "{h}: {x:?}");
        assert!(close(y[0], y_min, 1e-7 * h), "{h}: {y:?}");
        assert!(x[1] > 1.0 && y[0] < 0.0);
    }
}

#[test]
fn c3_the_local_curve_leaves_the_hairpin_by_an_eighth_of_its_width() {
    // Right, and current. In y the curve leaves [0, h] by h / (4 s (1 + s)) on
    // each side, with s = sqrt(1 + h^2): a closed form, about h / 8. In x it
    // passes 1 by about h^4 / 32, at h^2 / 8 of the second step. That is the
    // first term of the closed form, 0.8% over it at h = 0.1.
    for h in [1e-1f64, 1e-3, 1e-6] {
        let points = hairpin(h);
        let (curve, t) = local(&points);
        let (x, y) = extent_over(&curve, places(&t));
        let s = 1.0f64.hypot(h);
        let over = h / (4.0 * s * (1.0 + s));
        assert!(close(over, tangent_rise(1.0, (-1.0, h)) / 4.0, 1e-15 * h));
        assert!(
            close(y[0], -over, 1e-9 * h) && close(y[1], h + over, 1e-9 * h),
            "{h}: {y:?}"
        );
        let past = h.powi(4) / 32.0;
        assert!(x[1] <= 1.0 + past + 1e-15, "{h}: {x:?}");
        let turn = curve.point_at(t[1] + (t[2] - t[1]) * h * h / 8.0).unwrap();
        assert!(close(turn.x - 1.0, past, 0.01 * past + 1e-15), "{turn:?}");
    }
}

/// `y = |x - 1/2|` at 41 values of `x`, which are the parameters.
fn corner() -> (Vec<f64>, Vec<Point3>) {
    let t: Vec<f64> = (0..41).map(|i| f64::from(i) / 40.0).collect();
    let points = t
        .iter()
        .map(|&x| Point3::new(x, (x - 0.5).abs(), 0.0))
        .collect();
    (t, points)
}

fn free() -> EndCondition<'static, Point3, Vector3> {
    EndCondition::Free
}

/// The furthest a curve is from `y = |x - 1/2|` in `y`, at 20001 places.
fn off_the_corner(curve: &NurbsCurve) -> f64 {
    (0..=20000)
        .map(|i| curve.point_at(f64::from(i) / 20000.0).unwrap())
        .map(|p| (p.y - (p.x - 0.5).abs()).abs())
        .fold(0.0, f64::max)
}

#[test]
fn c3_a_corner_in_dense_data_takes_many_knots_at_degree_3() {
    // y = |x - 1/2| at 41 points, cubic, free ends. Right: within the tolerance
    // at every point, which is what is asked for. A corner is one knot repeated
    // to the degree, which a simple knot cannot make, so a caller who wants the
    // corner itself fits each side and joins them, as in the next test. Current:
    // simple knots only, so the count grows as the tolerance falls: 7, 10
    // and 19 for 1e-2, 1e-3 and 1e-6. The residual of the last depends on which
    // of two mirrored rows rounding puts first, so it is not recorded.
    let (t, points) = corner();
    let recorded = [
        (1e-2, 7, Some(8.941564285321644e-3)),
        (1e-3, 10, Some(7.274037562875462e-4)),
        (1e-6, 19, None),
    ];
    for (tolerance, count, residual) in recorded {
        let fit = approximate_curve(3, &t, &points, free(), free(), limits(tolerance)).unwrap();
        assert_eq!(fit.curve.knots().control_point_count() - 4, count);
        if let Some(residual) = residual {
            assert!(close(fit.max_residual, residual, 1e-9 * residual));
        }
        assert!(fit.max_residual <= tolerance);
    }
}

#[test]
fn c3_a_corner_fitted_as_two_sides_and_joined_is_exact() {
    // Right, and current: each side is a line, so it takes no interior knot, and
    // the join gives the knot 1/2 three times. Off by rounding only.
    let (t, points) = corner();
    let [left, right] = [0..=20, 20..=40].map(|side| {
        let (t, points) = (&t[side.clone()], &points[side]);
        let [start, end] = [points[0], points[20]].map(|position| EndCondition::Fixed {
            position,
            derivatives: &[],
        });
        let fit = approximate_curve(3, t, points, start, end, limits(1e-6)).unwrap();
        assert_eq!(fit.curve.knots().control_point_count(), 4);
        fit.curve
    });
    let joined = left.join(&right, numeric::Tolerance::default()).unwrap();
    assert_eq!(joined.knots().as_slice()[4..7], [0.5; 3]);
    assert_eq!(joined.knots().control_point_count(), 7);
    assert!(off_the_corner(&joined) <= 1e-15);
}

#[test]
fn c3_the_sag_bound_warns_that_one_piece_cuts_the_corner() {
    // Fitted in one piece to 1e-6 at the points, the curve is off by 4.25e-3
    // between them. `curve_sag_bound` says so: 5.89e-3. Both were worked in
    // exact rationals.
    let (t, points) = corner();
    let fit = approximate_curve(3, &t, &points, free(), free(), limits(1e-6)).unwrap();
    let off = off_the_corner(&fit.curve);
    assert!(close(off, 4.251523941142412e-3, 1e-9), "{off}");
    let bound = curve_sag_bound(&fit.curve, &t, &points).unwrap();
    assert!(close(bound, 5.8925564958455e-3, 1e-9), "{bound}");
}

// ---- S1: uneven spacing, surfaces ----

/// The grid `x = u`, `y = v`, `z = u^2`, with `u` spaced geometrically from
/// 6e-7 to 0.44 (ratio 1.8), 25 values, and 7 values of `v`.
fn geometric_grid() -> (Vec<f64>, Vec<f64>, Vec<Point3>) {
    let mut u = vec![0.0];
    let (mut sum, mut step) = (0.0, 1e-6);
    while sum < 1.0 {
        sum += step;
        step *= 1.8;
        u.push(sum);
    }
    let last = *u.last().unwrap();
    let u: Vec<f64> = u.iter().map(|x| x / last).collect();
    let v: Vec<f64> = (0..7).map(|i| f64::from(i) / 6.0).collect();
    let points = u
        .iter()
        .flat_map(|&a| v.iter().map(move |&b| Point3::new(a, b, a * a)))
        .collect();
    (u, v, points)
}

/// From each point of a grid to the surface at its parameters.
fn misses(surface: &NurbsSurface, u: &[f64], v: &[f64], points: &[Point3]) -> Vec<Vector3> {
    let at = |q: usize| surface.point_at(u[q / v.len()], v[q % v.len()]).unwrap();
    points.iter().enumerate().map(|(q, p)| at(q) - *p).collect()
}

fn worst_miss(surface: &NurbsSurface, u: &[f64], v: &[f64], points: &[Point3]) -> f64 {
    misses(surface, u, v, points)
        .iter()
        .fold(0.0, |worst, miss| worst.max(miss.length()))
}

fn surface_limits(tolerance: f64, max_interior_knots: usize) -> SurfaceLimits {
    SurfaceLimits {
        tolerance: FitTolerance::new(tolerance).unwrap(),
        max_u_interior_knots: max_interior_knots,
        max_v_interior_knots: max_interior_knots,
    }
}

fn interior(knots: &KnotVector) -> &[f64] {
    let end = knots.degree() + 1;
    &knots.as_slice()[end..knots.as_slice().len() - end]
}

#[test]
fn s1_geometric_spacing_is_exact_with_its_own_parameters_and_poor_with_centripetal_ones() {
    // Right: the nearest surface for the parameters it is given. The data is a
    // polynomial of degree 2 in `u` and 1 in `v`, so with parameters `u` and `v`
    // themselves a (2, 2) fit with no interior knot is exact. With the grid's
    // centripetal parameters `x = u` is no longer a quadratic of the parameter,
    // and the nearest surface misses all of line 23 by 0.065. A fit on given
    // knots does not call that an error. A caller who needs a tolerance asks for
    // one, as in the next test. Current: just that.
    let (u, v, points) = geometric_grid();
    let own = least_squares_surface(knots(2, &[]), knots(2, &[]), &u, &v, &points).unwrap();
    assert!(worst_miss(&own, &u, &v, &points) < 1e-11);

    let t = grid_parameters(&points, 25, 7, Parameterization::default()).unwrap();
    // The first parameters are 0, 2.6e-4, 6.1e-4: hundreds of times those of `u`.
    assert!(close(t.u[1], 0.0002615596020417595, 1e-15));
    let fit = least_squares_surface(knots(2, &[]), knots(2, &[]), &t.u, &t.v, &points).unwrap();
    let miss = worst_miss(&fit, &t.u, &t.v, &points);
    assert!(close(miss, 6.530928420181432e-2, 1e-9), "{miss}");
    let misses = misses(&fit, &t.u, &t.v, &points);
    // The seven points of a line tie but for rounding.
    let on_line = |k: usize| misses[7 * k].length();
    assert!(
        (0..25)
            .filter(|&k| k != 23)
            .all(|k| on_line(k) < 0.6 * miss)
    );
    assert!(close(on_line(23), miss, 1e-15));

    // That it is the nearest is seen without the solver: what is left over is
    // orthogonal to every product of basis functions, here written out.
    let bernstein = |t: f64| [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
    for (i, j) in (0..9).map(|n| (n / 3, n % 3)) {
        let mut sum = Vector3::new(0.0, 0.0, 0.0);
        for (q, &miss) in misses.iter().enumerate() {
            sum = sum + miss * (bernstein(t.u[q / 7])[i] * bernstein(t.v[q % 7])[j]);
        }
        assert!(sum.length() <= 1e-12, "{i} {j}: {sum:?}");
    }

    let err = approximate_surface(2, 2, &t.u, &t.v, &points, surface_limits(1e-6, 0)).unwrap_err();
    assert!(matches!(err, FitError::SurfaceToleranceNotMet { .. }));
}

#[test]
fn s1_a_tolerance_is_met_at_the_grid_lines_and_not_between_them() {
    // Right: within the tolerance at every point, which is what is asked for.
    // Current: met with knots in `u` only, 10 with centripetal parameters and 6
    // by chord length. The misses were worked in exact rationals on those knots.
    // How many there are and where is a pin. Not every parameterization gets
    // there: with uniform parameters the fit stops at 1.13e-6. Between the lines
    // the surface is off by a thousand times the tolerance and more, measured as
    // `z - x^2`. Nothing reports that. More lines there would show it, and with
    // the data's own parameters it does not happen, as the test above shows.
    let (_, _, points) = geometric_grid();
    let run = |by| {
        let t = grid_parameters(&points, 25, 7, by).unwrap();
        let fit = approximate_surface(2, 2, &t.u, &t.v, &points, surface_limits(1e-6, 60));
        (t, fit)
    };
    for (by, lines, most, between) in [
        (
            Parameterization::CENTRIPETAL,
            14..24,
            7.294143980e-7,
            1.0594e-3,
        ),
        (
            Parameterization::CHORD_LENGTH,
            18..24,
            6.485116014e-7,
            6.6864e-3,
        ),
    ] {
        let (t, fit) = run(by);
        let fit = fit.unwrap();
        assert_eq!(interior(fit.surface.u_knots()), &t.u[lines]);
        assert!(interior(fit.surface.v_knots()).is_empty());
        let worst = worst_miss(&fit.surface, &t.u, &t.v, &points);
        assert!(close(worst, most, 1e-13), "{worst}");
        assert!(fit.max_residual <= 1e-6 && close(fit.max_residual, worst, 1e-15));
        let off = places(&t.u)
            .map(|u| fit.surface.point_at(u, 0.3).unwrap())
            .fold(0.0f64, |off, p| off.max((p.z - p.x * p.x).abs()));
        assert!(close(off, between, 1e-7), "{off}");
    }
    let (achieved, ..) = stop(run(Parameterization::UNIFORM).1.unwrap_err());
    assert!(close(achieved, 1.1268474496e-6, 1e-13), "{achieved}");
}

// ---- S2: a pole ----

fn sphere_cap(pole: bool) -> (usize, usize, Vec<Point3>) {
    // Longitude over three quarters of a turn, latitude 0 to 90 degrees; the
    // last line along u is the pole. Its points are one point exactly, or
    // what cos(pi/2) leaves, about 6e-17.
    let (nu, nv) = (9, 7);
    let points = (0..nu)
        .flat_map(|k| (0..nv).map(move |l| (k, l)))
        .map(|(k, l)| {
            if pole && l == nv - 1 {
                return Point3::new(0.0, 0.0, 1.0);
            }
            let lon = 1.5 * std::f64::consts::PI * k as f64 / (nu - 1) as f64;
            let lat = std::f64::consts::FRAC_PI_2 * l as f64 / (nv - 1) as f64;
            Point3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
        })
        .collect();
    (nu, nv, points)
}

/// The control points at the end of `v`, where the pole is.
fn pole_side(surface: &NurbsSurface) -> Vec<Point3> {
    let count = surface.v_knots().control_point_count();
    let net = surface.control_points();
    net.iter().skip(count - 1).step_by(count).copied().collect()
}

#[test]
fn s2_a_pole_is_kept_and_the_normal_beside_it_points_outwards() {
    // Right: the pole is one point, so every control point of its side is that
    // point. The normal there is undefined, and beside it the normal is near
    // the sphere's, which points out. Current: just that, also when the pole is
    // only nearly one point. The pole has no say in the parameters, which are
    // evenly spaced. The surface misses the data by 0.036, not because of the
    // pole but because one knot is too few for three quarters of a turn: with
    // three knots it misses by 0.0052.
    let (nu, nv, exact) = sphere_cap(true);
    let near = sphere_cap(false).2;
    assert!(near[6].x != near[13].x, "the pole is spread");
    let recorded = [
        (vec![0.5], 3.5600316560898855e-2),
        (vec![0.25, 0.5, 0.75], 5.199974971803874e-3),
    ];
    for (interior, miss) in recorded {
        let [a, b] = [&exact, &near].map(|points| {
            let t = grid_parameters(points, nu, nv, Parameterization::default()).unwrap();
            assert!((0..nu).all(|k| close(t.u[k], k as f64 / 8.0, 1e-8)));
            assert!((0..nv).all(|l| close(t.v[l], l as f64 / 6.0, 1e-8)));
            let (ku, kv) = (knots(3, &interior), knots(3, &[]));
            let surface = least_squares_surface(ku, kv, &t.u, &t.v, points).unwrap();
            assert!(pole_side(&surface).iter().all(|&p| p == points[nv - 1]));
            let worst = worst_miss(&surface, &t.u, &t.v, points);
            assert!(close(worst, miss, 1e-9), "{worst}");
            surface
        });
        for (p, q) in a.control_points().iter().zip(b.control_points()) {
            assert!((*p - *q).length() < 1e-14, "{p:?} {q:?}");
        }
        for surface in [a, b] {
            for i in 0..=100 {
                let u = f64::from(i) / 100.0;
                assert_eq!(
                    surface.normal(u, 1.0),
                    Err(GeometryError::UndefinedNormal { u, v: 1.0 })
                );
                for off in [1e-3, 1e-6, 1e-9] {
                    let normal = surface.normal(u, 1.0 - off).unwrap();
                    let quarter = std::f64::consts::FRAC_PI_2;
                    let (longitude, latitude) = (3.0 * quarter * u, quarter * (1.0 - off));
                    let out = Vector3::new(
                        latitude.cos() * longitude.cos(),
                        latitude.cos() * longitude.sin(),
                        latitude.sin(),
                    );
                    assert!(normal.dot(out) >= 0.9996, "{u} {off}: {normal:?}");
                }
            }
        }
    }
}

#[test]
fn s2_a_pole_is_not_kept_and_its_normal_points_inwards() {
    // The fit of rows of numbers holds no side, since a side of equal numbers
    // need not be a point. Its control points there differ by 1.8e-3 in x and
    // lie at z = 0.99929, and its surface misses the data by 0.03553, a little
    // less than the 0.03560 of the one that keeps the pole. It runs a little
    // past the pole, so the normal there is defined and points the wrong way:
    // within 0.03 of -z, into the sphere, turning by 0.057 along the side.
    let (nu, nv, points) = sphere_cap(true);
    let t = grid_parameters(&points, nu, nv, Parameterization::default()).unwrap();
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let rows: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let net = least_squares_surface_control_points(&ku, &kv, &t.u, &t.v, &rows).unwrap();
    let net: Vec<Point3> = net.iter().map(|c| Point3::new(c[0], c[1], c[2])).collect();
    let weights = vec![1.0; net.len()];
    let surface = NurbsSurface::new(ku, kv, net, weights).unwrap();
    let side = pole_side(&surface);
    let x: Vec<f64> = side.iter().map(|p| p.x).collect();
    let spread =
        x.iter().cloned().fold(f64::MIN, f64::max) - x.iter().cloned().fold(f64::MAX, f64::min);
    assert!(close(spread, 1.7584e-3, 1e-6), "{spread}");
    assert!(side.iter().all(|p| close(p.z, 0.9992893821628259, 1e-12)));
    assert!(close(
        worst_miss(&surface, &t.u, &t.v, &points),
        3.5531225934755425e-2,
        1e-9
    ));

    let reference = surface.normal(0.0, 1.0).unwrap();
    assert!(close(reference.z, -0.9995952793307067, 1e-9));
    let mut turn = 0.0f64;
    for i in 0..=100 {
        let n = surface.normal(f64::from(i) / 100.0, 1.0).unwrap();
        let d = ((n.x - reference.x).powi(2)
            + (n.y - reference.y).powi(2)
            + (n.z - reference.z).powi(2))
        .sqrt();
        turn = turn.max(d);
        assert!(n.z < -0.9995, "{n:?}");
    }
    assert!(close(turn, 0.05720284803268098, 1e-9), "{turn}");
}

// ---- S3: near-duplicate lines, surfaces ----

/// Four lines along `v` with two points each, at u = 0, 1/2, 1/2 + `gap` and 1,
/// and a knot at 1/2, on degrees (2, 1).
fn two_near_lines(gap: f64, z: &[[f64; 1]; 8]) -> Result<Vec<[f64; 1]>, FitError> {
    least_squares_surface_control_points(
        &knots(2, &[0.5]),
        &knots(1, &[]),
        &[0.0, 0.5, 0.5 + gap, 1.0],
        &[0.0, 1.0],
        z,
    )
}

#[test]
fn s3_lines_a_hair_apart_across_a_knot_are_refused_by_the_rank_check() {
    // Right: refused under the documented limit, with the direction named. Lines
    // at u = 1/2 and 1/2 + gap, with a knot at 1/2, are two different lines and
    // determine the surface, but so close together the rounding of the data
    // decides it, as the next test shows. Current: just that. The ratio of the
    // pivots is 2.83 times the gap, so 4e-13 is accepted (ratio 1.1e-12) and
    // 3e-13 refused (8.5e-13, under RANK_RATIO_MIN = 1e-12), whatever the data.
    // The check is on the parameters alone.
    let run = |gap: f64| two_near_lines(gap, &[[0.0]; 8]);
    assert!(run(1e-3).is_ok() && run(1e-12).is_ok() && run(4e-13).is_ok());
    for gap in [3e-13, 1e-13] {
        let Err(FitError::GridParameters {
            direction: rcad_fit::Direction::U,
            fault: ParameterFault::RankDeficient { ratio, column },
        }) = run(gap)
        else {
            panic!("{gap}");
        };
        assert_eq!(column, 2);
        assert!(
            close(ratio, 2.83 * gap, 0.01 * gap) && ratio < RANK_RATIO_MIN,
            "{gap}: {ratio}"
        );
    }
}

#[test]
fn s3_over_the_limit_rounding_in_the_data_still_moves_a_control_point() {
    // The first control point is the value at 0 and the last the value at 1. The
    // middle two, c1 and c2, have their mean at 1/2, and at 1/2 + gap, where
    // s = 2 gap, the curve is (1 - s)^2 (c1 + c2) / 2 + 2 s (1 - s) c2 + s^2 c3.
    // So a change d of the value there moves c2 by d / (2 s (1 - s)), and one at
    // 1/2 moves them by as much: d / (4 gap) but for a share of about the gap.
    // That is a closed form. At a gap of 4e-13, one unit in the last place of a
    // value of 3 comes to 2.8e-4.
    let ulp = 3.0f64.next_up() - 3.0;
    let z = [0.0, 0.0, 3.0, 3.0, 3.0, 3.0, 1.0, 1.0].map(|z| [z]);
    for gap in [4e-13, 1e-12, 1e-9] {
        // The gap as it is stored.
        let stored = (0.5 + gap) - 0.5;
        let before = two_near_lines(gap, &z).unwrap();
        for row in 2..6 {
            // Rounding inside the fit counts for as much as one unit does, so
            // the change is of 4096.
            let mut changed = z;
            changed[row][0] += 4096.0 * ulp;
            let after = two_near_lines(gap, &changed).unwrap();
            let moved = before
                .iter()
                .zip(&after)
                .fold(0.0f64, |m, (a, b)| m.max((a[0] - b[0]).abs()));
            let expected = 4096.0 * ulp / (4.0 * stored);
            assert!(close(moved, expected, 1e-3 * expected), "{gap} {row}");
        }
    }
    let one = ulp / (4.0 * 4e-13);
    assert!(close(one, 2.8e-4, 1e-5), "{one}");
}

/// `approximate_surface` on lines along `v` at `u`, with the height `z` all along
/// each, and the points themselves.
fn lines_within(
    tolerance: f64,
    degree: usize,
    u: &[f64],
    z: &[f64],
) -> (Vec<Point3>, Result<SurfaceApproximation, FitError>) {
    let line = |(&x, &z): (&f64, &f64)| [0.0, 1.0].map(|y| Point3::new(x, y, z));
    let points: Vec<Point3> = u.iter().zip(z).flat_map(line).collect();
    let limits = surface_limits(tolerance, 60);
    let fit = approximate_surface(degree, 1, u, &[0.0, 1.0], &points, limits);
    (points, fit)
}

fn u_knots(fit: Result<SurfaceApproximation, FitError>) -> Vec<f64> {
    interior(fit.unwrap().surface.u_knots()).to_vec()
}

#[test]
fn s3_a_tolerance_is_met_where_no_knot_goes_between_the_lines_or_at_degree_1() {
    // Lines at u = 0, 1/2, 1/2 + gap and 1, and a tolerance of 1e-9. Right, and
    // current: the parabola u^2 is met with no knot, so the gap does not matter.
    // At degree 1 a knot has a line of its own, where its basis function is 1
    // and the others are 0. So no gap is too small, neither for the ridge
    // |u - 1/2| nor for a step of 1e-3 between the near lines.
    for gap in [1e-3, 1e-6, 1e-9, 4e-13, 3e-13, 1e-13, f64::EPSILON / 2.0] {
        let u = [0.0, 0.5, 0.5 + gap, 1.0];
        let fit = |degree, z: [f64; 4]| u_knots(lines_within(1e-9, degree, &u, &z).1);
        let parabola = u.map(|u| u * u);
        assert!(fit(2, parabola).is_empty(), "{gap}");
        assert_eq!(fit(1, u.map(|u| (u - 0.5).abs())), [0.5], "{gap}");
        let [a, b, c, d] = parabola;
        assert_eq!(fit(1, [a, b, c + 1e-3, d + 1e-3]), u[1..3], "{gap}");
    }
}

#[test]
fn s3_a_step_between_near_lines_makes_the_surface_swing_with_no_error() {
    // The parabola u^2 on the same four lines, with a step of 1e-3 from the third
    // line on, at degree 2. Right: within the tolerance at every point, which is
    // what is asked for. Current: just that, and the surface is useless between
    // the lines. One knot makes four control points for four lines, so it goes
    // through them all. To climb the step within the gap, the middle two are
    // near -step / (4 gap) and 1/2 + step / (4 gap), and the surface at u = 1/4 is
    // near 1/16 - step / (8 gap). These are closed forms, good to about the step
    // and the gap. At a gap of 1e-6 that is -125, for points from 0 to 1.
    let step = 1e-3;
    let run = |tolerance, gap: f64| {
        let u = [0.0, 0.5, 0.5 + gap, 1.0];
        let z = [0.0, 0.25, u[2] * u[2] + step, 1.0 + step];
        let (points, fit) = lines_within(tolerance, 2, &u, &z);
        (u, points, fit)
    };
    for (tolerance, gap) in [
        (1e-9, 1e-3),
        (1e-9, 1e-6),
        (1e-9, 1e-9),
        (1e-6, 1e-6),
        (1e-6, 4e-13),
    ] {
        let (u, points, fit) = run(tolerance, gap);
        let surface = fit.unwrap().surface;
        assert!(worst_miss(&surface, &u, &[0.0, 1.0], &points) <= tolerance);
        let swing = step / (4.0 * (u[2] - 0.5));
        let net = surface.control_points();
        assert_eq!(net.len(), 8);
        let low = surface.point_at(0.25, 0.3).unwrap().z;
        for (z, expected) in [
            (net[2].z, -swing),
            (net[4].z, 0.5 + swing),
            (low, 0.0625 - 0.5 * swing),
        ] {
            let off = 3e-3 + 1e-4 * swing;
            assert!(close(z, expected, off), "{tolerance} {gap}: {z} {expected}");
        }
    }
    // At a gap of 4e-13 the fit's own rounding, about 6e-8, is over a tolerance of
    // 1e-9, and four lines are too few for a second knot. Closer still, the rank
    // check refuses the first knot, and without it the step is missed by half.
    let reason = |tolerance, gap| stop_reason(run(tolerance, gap).2.unwrap_err());
    let rounding = reason(1e-9, 4e-13);
    assert!(
        matches!(rounding, StopReason::SchoenbergWhitney { .. }),
        "{rounding:?}"
    );
    for (tolerance, gap) in [(1e-9, 3e-13), (1e-6, 3e-13), (1e-6, 1e-13)] {
        let refused = reason(tolerance, gap);
        assert!(
            matches!(refused, StopReason::RankDeficient { .. }),
            "{tolerance} {gap}: {refused:?}"
        );
    }
    // The way round: one line instead of the two, half way between them.
    let merged = lines_within(1e-9, 2, &[0.0, 0.5, 1.0], &[0.0, 0.25 + 5e-4, 1.0 + step]).1;
    assert!(u_knots(merged).is_empty());
}

#[test]
fn s3_two_near_lines_that_agree_can_still_stop_the_fit_and_one_line_does_not() {
    // Nine lines, and a second one a hair after that at 3/8 with the same height.
    // Right: within the tolerance, or an error. Current: `Stalled` with six knots.
    // The two near lines then miss by 21 times the gap, one up and one down,
    // worked in exact rationals. They have knots on both sides, so no other fits
    // beside them. The two places left, 1/8 and 7/8, are for lines that are near
    // enough already. A seventh knot at 7/8 would make the fit exact.
    let lines = [0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0];
    let heights = [1.0, 3.0, 1.0, 2.0, 0.0, 3.0, 1.0, 2.0, 0.0];
    for (tolerance, gap) in [(1e-6, 1e-5), (1e-6, 1e-6), (1e-9, 1e-6), (1e-9, 1e-8)] {
        let near = 0.375 + gap;
        let (mut u, mut z) = (lines.to_vec(), heights.to_vec());
        u.insert(4, near);
        z.insert(4, heights[3]);
        let (points, fit) = lines_within(tolerance, 2, &u, &z);
        let err = fit.unwrap_err();
        assert!(
            matches!(
                err,
                FitError::SurfaceToleranceNotMet {
                    reason: StopReason::Stalled,
                    ..
                }
            ),
            "{err:?}"
        );
        let (achieved, u_count, v_count) = stop(err);
        assert_eq!((u_count, v_count), (6, 0));
        let expected = 21.0 * (near - 0.375);
        assert!(close(achieved, expected, 1e-4 * expected), "{achieved}");

        let seven = knots(2, &[0.25, 0.375, near, 0.5, 0.625, 0.75, 0.875]);
        let exact = least_squares_surface(seven, knots(1, &[]), &u, &[0.0, 1.0], &points).unwrap();
        assert!(worst_miss(&exact, &u, &[0.0, 1.0], &points) < 1e-13);

        // Two ways round it: degree 1, or one line instead of the two.
        assert_eq!(u_knots(lines_within(tolerance, 1, &u, &z).1), u[1..9]);
        let merged = lines_within(tolerance, 2, &lines, &heights).1;
        // Nine lines need six of the seven places, and which one is left out
        // hangs on the last bits.
        let taken = u_knots(merged);
        assert_eq!(taken.len(), 6);
        assert!(taken.iter().all(|k| lines[1..8].contains(k)), "{taken:?}");
    }
}

#[test]
fn s3_two_near_lines_that_agree_can_make_the_surface_swing_at_degree_3() {
    // Six lines, and a second one a hair after that at 4/5 with the same height.
    // Right: within the tolerance, or an error. Current: met with knots at 3/5 and
    // at both near lines. That makes seven control points for seven lines, and
    // only the last line lies after the near ones. The sixth control point is near
    // 1 / (2 gap) - 3, worked in exact rationals, and nothing reports it. With one
    // line instead of the two no control point is over 4. Closer still the rank
    // check stops the fit, and at this degree that starts at a far wider gap: the
    // ratio is near 17 gap^2, so 3e-7 is met (ratio 1.5e-12) and 2e-7 is not
    // (6.8e-13).
    let (lines, heights) = (
        [0.0, 0.2, 0.4, 0.6, 0.8, 1.0],
        [0.0, 1.0, 3.0, 3.0, 0.0, 1.0],
    );
    let merged = lines_within(1e-9, 3, &lines, &heights).1.unwrap().surface;
    assert_eq!(interior(merged.u_knots()), [0.4, 0.6]);
    assert!(merged.control_points().iter().all(|p| p.z.abs() < 4.1));
    let run = |gap: f64| {
        let u = [0.0, 0.2, 0.4, 0.6, 0.8, 0.8 + gap, 1.0];
        let z = [0.0, 1.0, 3.0, 3.0, 0.0, 0.0, 1.0];
        (u, lines_within(1e-9, 3, &u, &z).1)
    };
    for (gap, expected) in [
        (1e-3, 497.0025),
        (1e-6, 499996.99998812),
        (3e-7, 1666663.66692788),
    ] {
        let (u, fit) = run(gap);
        let surface = fit.unwrap().surface;
        assert_eq!(interior(surface.u_knots()), &u[3..6]);
        let sixth = surface.control_points()[10].z;
        assert!(close(sixth, expected, 1e-9 * expected), "{gap}: {sixth}");
    }
    for gap in [2e-7, 1e-7, 1e-9] {
        let reason = stop_reason(run(gap).1.unwrap_err());
        let StopReason::RankDeficient { ratio, .. } = reason else {
            panic!("{gap}: {reason:?}");
        };
        let expected = 16.94 * gap * gap;
        assert!(close(ratio, expected, 0.01 * expected), "{gap}: {ratio}");
    }
}

// ---- S4: a near-cusp, surfaces ----

fn cone() -> (Vec<f64>, Vec<Point3>) {
    let t: Vec<f64> = (0..=16).map(|i| f64::from(i) / 16.0).collect();
    let points = t
        .iter()
        .flat_map(|&u| t.iter().map(move |&v| (u, v)))
        .map(|(u, v)| Point3::new(u, v, ((u - 0.5).powi(2) + (v - 0.5).powi(2)).sqrt()))
        .collect();
    (t, points)
}

fn stop(e: FitError) -> (f64, usize, usize) {
    match e {
        FitError::SurfaceToleranceNotMet {
            achieved,
            u_interior_knots,
            v_interior_knots,
            ..
        } => (achieved, u_interior_knots, v_interior_knots),
        other => panic!("{other:?}"),
    }
}

fn stop_reason(e: FitError) -> StopReason {
    match e {
        FitError::SurfaceToleranceNotMet { reason, .. } => reason,
        other => panic!("{other:?}"),
    }
}

#[test]
fn s4_a_cone_tip_makes_the_residual_rise_with_more_knots() {
    // z = distance from (1/2, 1/2) on 17 by 17, degree (3, 3), and fewer knots
    // than a tolerance of 1e-9 takes. Right: one more knot never raises the sum
    // of the squared residuals. The largest one may rise, and the next test shows
    // both. Current: the largest falls from 7.3e-2 with one knot in each
    // direction to 9.45e-4 with seven, and is 9.58e-4 with eight.
    let (t, points) = cone();
    let recorded = [
        7.269748431298448e-2,
        6.700922189064368e-2,
        4.8657045630764485e-2,
        4.510148494300907e-2,
        2.310413452039059e-2,
        2.0340506638389082e-2,
        9.452022721849239e-4,
        9.583066970283419e-4,
    ];
    let mut last = f64::MAX;
    let mut rose = false;
    for (i, &expected) in recorded.iter().enumerate() {
        let budget = i + 1;
        let limits = surface_limits(1e-9, budget);
        let (achieved, u, v) =
            stop(approximate_surface(3, 3, &t, &t, &points, limits).unwrap_err());
        assert_eq!((u, v), (budget, budget));
        assert!(
            close(achieved, expected, 1e-9 * expected),
            "{budget}: {achieved}"
        );
        rose |= achieved > last;
        last = achieved;
    }
    assert!(rose);
    // What a caller can do after that stop: ask again, with what was reached as
    // the tolerance. Here that gives the better fit with seven, a number and not
    // a promise.
    let limits = surface_limits(last, 8);
    let again = approximate_surface(3, 3, &t, &t, &points, limits).unwrap();
    assert_eq!(interior(again.surface.u_knots()).len(), 7);
    assert_eq!(interior(again.surface.v_knots()).len(), 7);
    assert!(close(again.max_residual, recorded[6], 1e-12));
}

#[test]
fn s4_one_more_knot_each_way_lowers_the_sum_of_squares_and_raises_the_largest() {
    // The fit with seven knots each way, and all 64 ways to add one more data
    // parameter to `u` and one to `v`. Right: the sum of squares falls, since
    // every surface on the old knots is one on the new knots too. Current: it
    // falls to 0.9023 of what it was or less. The largest residual rises in every
    // one, so the stop above had no better choice. Adding 5/16 to both gives what
    // it reached with eight.
    let (t, points) = cone();
    let seven = approximate_surface(3, 3, &t, &t, &points, surface_limits(9.5e-4, 7)).unwrap();
    assert!(close(seven.max_residual, 9.452022721849e-4, 1e-12));
    let base = interior(seven.surface.u_knots());
    assert_eq!(
        base,
        [4.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0].map(|k| k / 16.0)
    );
    assert_eq!(interior(seven.surface.v_knots()), base);

    let z: Vec<[f64; 1]> = points.iter().map(|p| [p.z]).collect();
    // The sum of squares and the largest residual.
    let fit = |u: &[f64], v: &[f64]| {
        let (u, v) = (knots(3, u), knots(3, v));
        let net = least_squares_surface_control_points(&u, &v, &t, &t, &z).unwrap();
        let net = net.iter().map(|c| Point3::new(0.0, 0.0, c[0])).collect();
        let weights = vec![1.0; u.control_point_count() * v.control_point_count()];
        let surface = NurbsSurface::new(u, v, net, weights).unwrap();
        points.iter().fold((0.0, 0.0f64), |(sum, most), p| {
            let miss = surface.point_at(p.x, p.y).unwrap().z - p.z;
            (sum + miss * miss, most.max(miss.abs()))
        })
    };
    let (sum, most) = fit(base, base);
    assert!(close(sum, 9.670117589521598e-6, 1e-15), "{sum}");
    let with = |knot: f64| {
        let mut all = base.to_vec();
        all.insert(all.partition_point(|&k| k < knot), knot);
        all
    };
    let more = || t[1..16].iter().copied().filter(|k| !base.contains(k));
    let pairs: Vec<(f64, f64)> = more().flat_map(|a| more().map(move |b| (a, b))).collect();
    assert_eq!(pairs.len(), 64);
    let mut highest = 0.0f64;
    for (a, b) in pairs {
        let (less, rises) = fit(&with(a), &with(b));
        assert!(less < sum && rises > most, "{a} {b}: {less} {rises}");
        highest = highest.max(less / sum);
        if (a, b) == (0.3125, 0.3125) {
            assert!(close(rises, 9.583066970283e-4, 1e-12), "{rises}");
        }
    }
    assert!(close(highest, 0.902272122285, 1e-9), "{highest}");
}

#[test]
fn s4_thirteen_knots_each_way_go_through_every_point() {
    // Right, and current: 13 interior knots at degree 3 make 17 control points
    // each way, as many as there are points, so the surface goes through them
    // all. With 12 it stops.
    let (t, points) = cone();
    let run = |budget| approximate_surface(3, 3, &t, &t, &points, surface_limits(1e-9, budget));
    let (_, u, v) = stop(run(12).unwrap_err());
    assert_eq!((u, v), (12, 12));
    let fit = run(13).unwrap();
    assert_eq!(fit.surface.u_knots().control_point_count(), 17);
    assert_eq!(fit.surface.v_knots().control_point_count(), 17);
    assert!(fit.max_residual < 1e-14, "{}", fit.max_residual);
}

#[test]
fn s4_a_cone_at_degree_1_takes_every_data_parameter() {
    // Right: the cone is piecewise linear only along lines through its tip;
    // a degree 1 tensor surface cannot make it, so it interpolates. Current:
    // 15 interior knots each way (every interior data parameter) and no miss
    // but rounding, for a tolerance of 1e-3.
    let (t, points) = cone();
    let fit = approximate_surface(1, 1, &t, &t, &points, surface_limits(1e-3, 30)).unwrap();
    assert_eq!(fit.surface.u_knots().control_point_count(), 17);
    assert_eq!(fit.surface.v_knots().control_point_count(), 17);
    assert!(fit.max_residual < 1e-15);
}
