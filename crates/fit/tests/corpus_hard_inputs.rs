//! The hard-input corpus for fitting: uneven spacing, near-duplicates and
//! near-cusps, in curves and in surfaces.
//!
//! Each case records what the fit does now, wrong answers included, so that a
//! change to the algorithm shows up as a change here. Every case says what the
//! right answer is, worked out from how the input was built and not from the
//! fit, and checks it where the fit can meet it. The recorded numbers were
//! worked again in exact rationals, apart from this crate, except the rank
//! ratios. Where a number comes from sampling or from a cancellation, the
//! tolerance of its check says so. A changed recorded answer is a finding to
//! look at, not a test to loosen.

use fit::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, ParameterFault, Parameterization,
    RANK_RATIO_MIN, SurfaceLimits, approximate_curve, approximate_surface, grid_parameters,
    interpolate_curve, least_squares_surface, least_squares_surface_control_points,
};
use geometry::{GeometryError, Point3, Surface, Vector3};
use nurbs::{KnotVector, NurbsSurface};

fn knots(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn free() -> EndCondition<'static, Point3, Vector3> {
    EndCondition::Free
}

fn xy(points: &[(f64, f64)]) -> Vec<Point3> {
    points
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect()
}

/// Where the curve is in `y` and in `x`, over 20001 places: the extremes,
/// good to about 1e-8 for these curves.
fn extent(curve: &nurbs::NurbsCurve) -> ([f64; 2], [f64; 2]) {
    let (mut x, mut y) = ([f64::MAX, f64::MIN], [f64::MAX, f64::MIN]);
    for i in 0..=20000 {
        let p = curve.point_at(f64::from(i) / 20000.0).unwrap();
        x = [x[0].min(p.x), x[1].max(p.x)];
        y = [y[0].min(p.y), y[1].max(p.y)];
    }
    (x, y)
}

// ---- C1: uneven spacing, curves ----

#[test]
fn c1_uneven_spacing_overshoots_whatever_the_exponent() {
    // Four points 0.001 apart on y = 0, then two far ones rising to (1, 1).
    // Right: a curve through them that stays between y = 0 and y = 1.
    // Current: all three parameterizations pass through every point and
    // leave the band: all three dip under 0, by most with uniform parameters
    // and least with chord length, and the last two also rise above 1.
    let points = xy(&[
        (0.0, 0.0),
        (0.001, 0.0),
        (0.002, 0.0),
        (0.003, 0.0),
        (0.5, 0.5),
        (1.0, 1.0),
    ]);
    // (exponent, lowest y, highest y)
    let recorded = [
        (0.0, -4.005480566406244e-2, 1.0),
        (0.5, -1.033748378455175e-5, 1.0189768324340025),
        (1.0, -6.102430067094788e-10, 1.024870184314004),
    ];
    for (exponent, low, high) in recorded {
        let t = Parameterization::new(exponent)
            .unwrap()
            .parameters(&points)
            .unwrap();
        let curve = interpolate_curve(3, &t, &points, &[], &[]).unwrap();
        for (&ti, p) in t.iter().zip(&points) {
            let q = curve.point_at(ti).unwrap();
            assert!(close(q.x, p.x, 1e-12) && close(q.y, p.y, 1e-12));
        }
        let (_, y) = extent(&curve);
        assert!(
            close(y[0], low, 1e-7) && close(y[1], high, 1e-7),
            "{exponent}: {y:?}"
        );
        // The finding: every one dips under 0, and the last two rise over 1.
        assert!(y[0] < 0.0 && (exponent == 0.0 || y[1] > 1.0));
    }
}

// ---- C2: near-duplicate points, curves ----

fn near_duplicate(gap: f64) -> Vec<Point3> {
    xy(&[(0.0, 0.0), (1.0, 0.0), (1.0 + gap, 0.0), (2.0, 1.0)])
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
    // Right: both fit, since the points differ and the curve through them is
    // well defined; its condition grows as the gap shrinks. Current: with
    // centripetal parameters (steps are square roots, so the gap counts for
    // far more) all gaps down to one ulp of 1 are fitted, and the curve stays
    // between y = 0 and y = 1 but for a dip of 7.9e-5 at 1e-3. With chord length,
    // a gap of 1e-9 is fitted and a gap of 1e-13 gives parameters 4e-14
    // apart, and the collocation matrix is refused as nearly singular: its
    // ratio is of the order of the gap. One ulp gives a ratio of about 0.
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

// ---- C3: near-cusps, curves ----

#[test]
fn c3_a_hairpin_overshoots_its_turn_by_a_fixed_fraction() {
    // (0,0) to (1,0), then back to (0,h) and on to (-1,h): a turn of nearly
    // 180 degrees at (1, 0). Right: a curve that does not go beyond x = 1 and
    // stays within the data's y range [0, h]. Current: the cubic through
    // the four points goes 2.6% past x = 1 and 25% of h below 0 and above h
    // for every h from 0.1 to 1e-6. The overshoot does not shrink with the
    // hairpin; it scales with it, which is the finding.
    let recorded = [
        (1e-1, 1.0259559773912417, -2.5087486962306754e-2),
        (1e-3, 1.0264004308658707, -2.517126374031114e-4),
        (1e-6, 1.02640047573433, -2.5171272172854055e-7),
    ];
    for (h, x_max, y_min) in recorded {
        let points = xy(&[(0.0, 0.0), (1.0, 0.0), (0.0, h), (-1.0, h)]);
        let t = Parameterization::default().parameters(&points).unwrap();
        let curve = interpolate_curve(3, &t, &points, &[], &[]).unwrap();
        let (x, y) = extent(&curve);
        assert!(close(x[1], x_max, 1e-7), "{h}: {x:?}");
        assert!(close(y[0], y_min, 1e-7 * h), "{h}: {y:?}");
        assert!(x[1] > 1.0 && y[0] < 0.0);
    }
}

#[test]
fn c3_a_corner_in_dense_data_takes_many_knots_at_degree_3() {
    // y = |x - 1/2| at 41 points, cubic, free ends. Right: a corner is one
    // knot repeated to the degree, which a simple knot cannot make. Current:
    // simple knots only, so the count grows as the tolerance falls: 7, 10
    // and 19 for 1e-2, 1e-3 and 1e-6. The residual of the last depends on which
    // of two mirrored rows rounding puts first, so it is not recorded.
    let t: Vec<f64> = (0..41).map(|i| f64::from(i) / 40.0).collect();
    let points: Vec<Point3> = t
        .iter()
        .map(|&x| Point3::new(x, (x - 0.5).abs(), 0.0))
        .collect();
    let recorded = [
        (1e-2, 7, Some(8.941564285321644e-3)),
        (1e-3, 10, Some(7.274037562875462e-4)),
        (1e-6, 19, None),
    ];
    for (tolerance, count, residual) in recorded {
        let limits = ApproximationLimits {
            tolerance: FitTolerance::new(tolerance).unwrap(),
            max_interior_knots: 60,
        };
        let fit = approximate_curve(3, &t, &points, free(), free(), limits).unwrap();
        assert_eq!(fit.curve.knots().control_point_count() - 4, count);
        if let Some(residual) = residual {
            assert!(close(fit.max_residual, residual, 1e-9 * residual));
        }
        assert!(fit.max_residual <= tolerance);
    }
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

fn worst_miss(surface: &nurbs::NurbsSurface, u: &[f64], v: &[f64], points: &[Point3]) -> f64 {
    let mut worst = 0.0f64;
    for (q, p) in points.iter().enumerate() {
        let s = surface.point_at(u[q / v.len()], v[q % v.len()]).unwrap();
        let d = ((s.x - p.x).powi(2) + (s.y - p.y).powi(2) + (s.z - p.z).powi(2)).sqrt();
        worst = worst.max(d);
    }
    worst
}

#[test]
fn s1_geometric_spacing_is_exact_with_its_own_parameters_and_poor_with_centripetal_ones() {
    // Right: the surface is a polynomial of degree 2 in `u` and 1 in `v`, so
    // with parameters `u` and `v` themselves a (2, 2) fit with no interior
    // knot is exact. Current: with the grid's centripetal parameters
    // `x = u` is no longer a quadratic of the parameter and the fit misses a
    // point by 0.065, with no warning, because a fit that misses is not an
    // error. Only an approximation to a tolerance says so.
    let (u, v, points) = geometric_grid();
    let own = least_squares_surface(knots(2, &[]), knots(2, &[]), &u, &v, &points).unwrap();
    assert!(worst_miss(&own, &u, &v, &points) < 1e-11);

    let t = grid_parameters(&points, 25, 7, Parameterization::default()).unwrap();
    // The first parameters are 0, 2.6e-4, 6.1e-4: hundreds of times those of `u`.
    assert!(close(t.u[1], 0.0002615596020417595, 1e-15));
    let fit = least_squares_surface(knots(2, &[]), knots(2, &[]), &t.u, &t.v, &points).unwrap();
    let miss = worst_miss(&fit, &t.u, &t.v, &points);
    assert!(close(miss, 6.530928420181432e-2, 1e-9), "{miss}");

    let limits = SurfaceLimits {
        tolerance: FitTolerance::new(1e-6).unwrap(),
        max_u_interior_knots: 0,
        max_v_interior_knots: 0,
    };
    let err = approximate_surface(2, 2, &t.u, &t.v, &points, limits).unwrap_err();
    assert!(matches!(err, FitError::SurfaceToleranceNotMet { .. }));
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
fn s2_a_pole_given_as_rows_is_not_kept_and_its_normal_points_inwards() {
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

#[test]
fn s3_lines_a_hair_apart_across_a_knot_are_refused_by_the_rank_check() {
    // Right: lines at u = 1/2 and 1/2 + gap, with a knot between them, are two
    // different lines and determine the surface, but the less the gap the
    // worse the system. Current: the ratio of the pivots is 2.83 times the
    // gap, so 4e-13 is accepted (ratio 1.1e-12) and 3e-13 refused (8.5e-13,
    // under RANK_RATIO_MIN = 1e-12), whatever the data, with the
    // direction named. The check is on the parameters alone.
    let run = |gap: f64| {
        least_squares_surface_control_points(
            &knots(2, &[0.5]),
            &knots(1, &[]),
            &[0.0, 0.5, 0.5 + gap, 1.0],
            &[0.0, 1.0],
            &[[0.0]; 8],
        )
    };
    assert!(run(1e-3).is_ok() && run(1e-12).is_ok() && run(4e-13).is_ok());
    for gap in [3e-13, 1e-13] {
        let Err(FitError::GridParameters {
            direction: fit::Direction::U,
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

#[test]
fn s4_a_cone_tip_makes_the_residual_rise_with_more_knots() {
    // z = distance from (1/2, 1/2) on 17 by 17, degree (3, 3), a tolerance no
    // budget reaches. Right: the largest residual does not rise when knots are
    // added. Current: only the sum of squares has that property. This falls
    // from 7.3e-2 with one knot in each direction to 9.45e-4 with seven, and
    // rises to 9.58e-4 with eight, with no warning.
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
        let limits = SurfaceLimits {
            tolerance: FitTolerance::new(1e-9).unwrap(),
            max_u_interior_knots: budget,
            max_v_interior_knots: budget,
        };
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
}

#[test]
fn s4_a_cone_at_degree_1_takes_every_data_parameter() {
    // Right: the cone is piecewise linear only along lines through its tip;
    // a degree 1 tensor surface cannot make it, so it interpolates. Current:
    // 15 interior knots each way (every interior data parameter) and no miss
    // but rounding, for a tolerance of 1e-3.
    let (t, points) = cone();
    let limits = SurfaceLimits {
        tolerance: FitTolerance::new(1e-3).unwrap(),
        max_u_interior_knots: 30,
        max_v_interior_knots: 30,
    };
    let fit = approximate_surface(1, 1, &t, &t, &points, limits).unwrap();
    assert_eq!(fit.surface.u_knots().control_point_count(), 17);
    assert_eq!(fit.surface.v_knots().control_point_count(), 17);
    assert!(fit.max_residual < 1e-15);
}
