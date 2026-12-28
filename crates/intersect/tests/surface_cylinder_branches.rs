//! Two cylinders where every ruling of the thinner meets the wider: two closed
//! curves. The oracle is the quadratic in the height along each ruling, worked
//! out here from the surfaces in model coordinates, and for axes at right
//! angles its square root.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, range, tol};
use crate::support::{CheckOptions, check_intersection};
use crate::surface_common::{Rng, checked, ends, solve};
use crate::surface_cylinder_sweeps::moved;
use crate::surface_cylinders::{FULL, both_ways, upright};
use crate::surface_plane_cylinder_conics::distance_to;
use geometry::{Cylinder, GeometryError, Point3, Surface};
use rcad_intersect::{Contact, IntersectError, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, TAU};

/// The cylinder of radius `radius` whose axis makes `angle` with z in the xz
/// plane and passes through `(0, apart, 0)`, between `-reach` and `reach`.
pub fn slanted(radius: f64, angle: f64, apart: f64, reach: f64) -> Cylinder {
    let (sin, cos) = angle.sin_cos();
    let f = frame([0.0, apart, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    cylinder(f, radius, FULL, (-reach, reach))
}

/// The two points of the ruling of `a` at `u` that are on the surface of `b`,
/// the lower height first: the roots of `|d x z|^2 = s^2` with `d` from the
/// origin of `b` along its axis `z`, which is a quadratic in the height.
pub fn on_ruling(a: &Cylinder, b: &Cylinder, u: f64) -> Option<[Point3; 2]> {
    let (one, two) = (a.frame(), b.frame());
    let out = one.x_axis() * u.cos() + one.y_axis() * u.sin();
    let foot = one.origin() + out * a.radius();
    let (d, up, z) = (foot - two.origin(), one.z_axis(), two.z_axis());
    let (from, along) = (d.cross(z), up.cross(z));
    let half = from.dot(along);
    let square = along.dot(along);
    let rest = from.dot(from) - b.radius() * b.radius();
    let under = half * half - square * rest;
    (under >= 0.0).then(|| [-1.0, 1.0].map(|k| foot + up * ((k * under.sqrt() - half) / square)))
}

/// Whether `point` is inside the turn and heights of `patch` by `margin`, or
/// outside by no more than it if it is negative.
pub fn inside(patch: &Cylinder, point: Point3, margin: f64) -> bool {
    let f = patch.frame();
    let d = point - f.origin();
    let height = d.dot(f.z_axis());
    let angle = d.dot(f.y_axis()).atan2(d.dot(f.x_axis()));
    let (turn, heights) = (patch.u_domain(), patch.v_domain());
    let past = (angle - turn.start() - margin).rem_euclid(TAU);
    let turned = turn.length() >= TAU || past <= turn.length() - 2.0 * margin;
    turned && height >= heights.start() + margin && height <= heights.end() - margin
}

/// How far `p` is from the result, looking on each curve about the parameter
/// `u`, which is the angle on the thinner cylinder. A search from evenly spaced
/// samples can miss on a curve that runs metres for a radian.
fn off_at(result: &SurfaceIntersection, u: f64, p: Point3) -> f64 {
    let curves = result.curves().iter().flat_map(|c| {
        let domain = c.curve.domain();
        [-1.0, 0.0, 1.0, 2.0].map(|turns| {
            let held = |t: f64| t.clamp(domain.start(), domain.end());
            let off = |t: f64| (c.curve.evaluate(t).unwrap() - p).length();
            let mut best = held(u + turns * TAU);
            let mut step = 0.05;
            for _ in 0..60 {
                let around = [best - step, best, best + step].map(held);
                let nearer = |a: &f64, b: &f64| off(*a).total_cmp(&off(*b));
                best = around.into_iter().min_by(nearer).unwrap();
                step /= 2.0;
            }
            off(best)
        })
    });
    let points = result.points().iter().map(|q| (q.point - p).length());
    curves.chain(points).fold(f64::INFINITY, f64::min)
}

/// Every point of the rulings of `a`, the thinner, that is inside both patches
/// is within the tolerance of the result.
fn expect_all_rulings(a: &Cylinder, b: &Cylinder, result: &SurfaceIntersection, within: f64) {
    for i in 0..90 {
        let u = TAU * f64::from(i) / 90.0 + 0.01;
        let found = on_ruling(a, b, u).expect("every ruling meets the other");
        for p in found {
            if inside(a, p, 1e-6) && inside(b, p, 1e-6) {
                let off = off_at(result, u, p);
                assert!(off < within, "{u}: {p:?} is {off} from the result");
            }
        }
    }
}

/// Every curve is within its stated error of both surfaces, at many points.
pub fn expect_on_both(a: &Cylinder, b: &Cylinder, result: &SurfaceIntersection) {
    for curve in result.curves() {
        assert!(curve.error <= tol().linear(), "{}", curve.error);
        let domain = curve.curve.domain();
        for i in 0..=4000 {
            let t = domain.start() + domain.length() * f64::from(i) / 4000.0;
            let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
            for c in [a, b] {
                let d = p - c.frame().origin();
                let off = d.cross(c.frame().z_axis()).length() - c.radius();
                let rounding = 1e-11 + 64.0 * f64::EPSILON * d.length();
                assert!(
                    off.abs() <= curve.error + rounding,
                    "{t}: {off} {}",
                    curve.error
                );
                // Before its p-curves a curve keeps a quarter of the tolerance.
                let quarter = tol().linear() / 4.0;
                assert!(off.abs() <= quarter + rounding, "{t}: {off}");
            }
        }
    }
}

/// The result is two closed curves of crossing surfaces and nothing else.
fn expect_two_loops(result: &SurfaceIntersection) {
    assert_eq!(result.curves().len(), 2, "{result:?}");
    assert!(result.points().is_empty(), "{result:?}");
    for curve in result.curves() {
        assert!(curve.closed, "{result:?}");
        assert_eq!(curve.contact, Contact::Transversal);
        // A whole loop ends where it starts, to the bit.
        let domain = curve.curve.domain();
        let [start, end] = [domain.start(), domain.end()];
        let at = |t| curve.curve.evaluate(t).unwrap();
        assert_eq!(at(start), at(end));
    }
}

/// The curves of two results at the same parameters are the same points.
pub fn expect_same_curves(one: &SurfaceIntersection, two: &SurfaceIntersection) {
    assert_eq!(one.curves().len(), two.curves().len());
    for (x, y) in one.curves().iter().zip(two.curves()) {
        assert_eq!(x.curve.domain(), y.curve.domain());
        let domain = x.curve.domain();
        for i in 0..=100 {
            let t = domain.start() + domain.length() * f64::from(i) / 100.0;
            let t = t.min(domain.end());
            assert_eq!(x.curve.evaluate(t).unwrap(), y.curve.evaluate(t).unwrap());
        }
    }
}

#[test]
fn axes_at_right_angles_cross_in_the_two_curves_of_the_square_root() {
    // The wider lies along x, `apart` along y: a point of the thinner at angle
    // `t` meets it at the heights `±sqrt(s^2 - (r sin t - apart)^2)`.
    for (radius, other, apart) in [(1.0, 2.0, 0.0), (1.0, 2.0, 0.5), (3.0, 7.0, -2.0)] {
        let a = upright(0.0, 0.0, radius, FULL, (-10.0, 10.0));
        let b = slanted(other, FRAC_PI_2, apart, 10.0);
        let results = both_ways(&a, &b).map(|(first, second)| checked(first, second));
        expect_same_curves(&results[0], &results[1]);
        for result in &results {
            expect_two_loops(result);
            expect_on_both(&a, &b, result);
            for i in 0..90 {
                let t = TAU * f64::from(i) / 90.0 + 0.01;
                let height = (other * other - (radius * t.sin() - apart).powi(2)).sqrt();
                for z in [height, -height] {
                    let p = Point3::new(radius * t.cos(), radius * t.sin(), z);
                    assert!(distance_to(result, p) < tol().linear(), "{radius} {t}");
                }
            }
        }
    }
}

#[test]
fn skew_axes_at_any_angle_follow_the_quadratic_on_each_ruling() {
    for (radius, other, angle, apart) in [
        (1.0, 3.0, FRAC_PI_3, 1.0),
        (2.0, 2.5, 1.2, 0.25),
        (1.0, 3.0, 0.3, -1.5),
        (5.0, 9.0, 0.05, 2.0),
        (1.0, 3.0, FRAC_PI_3, 0.0),
    ] {
        let reach = 2.0 * (radius + other) / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        let results = both_ways(&a, &b).map(|(first, second)| checked(first, second));
        expect_same_curves(&results[0], &results[1]);
        for result in &results {
            expect_two_loops(result);
            expect_on_both(&a, &b, result);
            expect_all_rulings(&a, &b, result, tol().linear());
        }
    }
}

#[test]
fn a_curve_stays_near_the_exact_one_where_the_surfaces_cross_flatly() {
    // Near two rulings the surfaces cross at a flat angle, and a curve that is
    // only near both could slide along them, by over 3 and over 50 tolerances.
    let inside = 10.0 * tol().linear();
    for (radius, other, angle, apart) in [
        (100.0, 100.1, FRAC_PI_2, 0.0),
        (10.0, 10.001, FRAC_PI_2, 0.0),
        (10.0, 20.0, 0.1, 10.0 - inside),
    ] {
        let reach = 3.0 * (radius + other) / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        let result = solve(&a, &b, tol());
        expect_two_loops(&result);
        expect_on_both(&a, &b, &result);
        // About a turn, and closer about the ruling nearest to the wider's
        // surface.
        expect_all_rulings(&a, &b, &result, tol().linear());
        for i in -40..=40 {
            let u = 3.0 * FRAC_PI_2 + f64::from(i) * 2.5e-3;
            for p in on_ruling(&a, &b, u).unwrap() {
                let off = off_at(&result, u, p);
                assert!(off < tol().linear(), "{u}: {off}");
            }
        }
    }
}

/// The lowest height of the upper curve where `b` cuts the
/// upright `a`.
fn lowest_of_the_upper(a: &Cylinder, b: &Cylinder) -> f64 {
    let at = |u: f64| on_ruling(a, b, u).unwrap()[1].z;
    let lower = |x: &f64, y: &f64| at(*x).total_cmp(&at(*y));
    let turn = (0..720).map(|i| TAU * f64::from(i) / 720.0);
    let mut best = turn.min_by(lower).unwrap();
    let mut step = TAU / 720.0;
    for _ in 0..60 {
        best = [best, best - step, best + step]
            .into_iter()
            .min_by(lower)
            .unwrap();
        step /= 2.0;
    }
    at(best)
}

#[test]
fn a_rim_beside_the_lowest_point_of_a_leaning_curve_keeps_the_loop_or_cuts_it() {
    let t = tol().linear();
    // How far under the lowest point the rim is.
    let first = [t, 1e-3 * t, 0.0, -1e-2 * t, -t];
    let second = [10.0, 0.0, -1.0].map(|k| k * t);
    let cases: [(f64, f64, f64, f64, &[f64]); 2] = [
        (15.0, 15.0, 4.5, 8.971_683_398_819_954, &first),
        (20.0, 1.0, 9.5, 178.942_343_382_893_94, &second),
    ];
    for (other, degrees, apart, lowest, under) in cases {
        let angle = f64::to_radians(degrees);
        let reach = 3.0 * (10.0 + other) / angle.sin();
        let whole = upright(0.0, 0.0, 10.0, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        let rim = lowest_of_the_upper(&whole, &b);
        assert!((rim - lowest).abs() < 1e-9, "{rim}");
        let cut = |under: f64| upright(0.0, 0.0, 10.0, FULL, (rim - under, reach));
        let found = |&under: &f64| intersect_surfaces(&cut(under), &b, tol());
        let found: Vec<_> = under.iter().map(found).collect();
        let refused = under.iter().zip(&found).filter(|(_, r)| r.is_err());
        let refused: Vec<&f64> = refused.map(|(under, _)| under).collect();
        assert!(refused.is_empty(), "{degrees}: {refused:?}");
        for (&under, result) in under.iter().zip(&found) {
            let (a, result) = (cut(under), result.as_ref().unwrap());
            check_intersection(&a, &b, result, tol(), &CheckOptions::default());
            // A rim at the lowest point, up to rounding, does not cut (`<=`).
            assert_eq!(result.curves().len(), 1, "{under}: {result:?}");
            assert!(result.points().is_empty(), "{under}: {result:?}");
            assert_eq!(result.curves()[0].closed, under >= 0.0, "{under}");
            expect_on_both(&a, &b, result);
            expect_all_rulings(&a, &b, result, t);
        }
    }
}

/// Two whole cylinders with no closed form whose turns start `seams` round from
/// the plane of the axes, and how far the exact curves are from the result at
/// the most, closest about the two rulings nearest to the wider's surface.
fn worst_of(radius: f64, other: f64, angle: f64, apart: f64, seams: [f64; 2]) -> f64 {
    let reach = 3.0 * (radius + other) / angle.sin();
    let (sin, cos) = angle.sin_cos();
    let [(s, c), (t, d)] = seams.map(f64::sin_cos);
    let one = frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]);
    let two = frame([0.0, apart, 0.0], [sin, 0.0, cos], [d * cos, t, -d * sin]);
    let a = cylinder(one, radius, FULL, (-reach, reach));
    let b = cylinder(two, other, FULL, (-reach, reach));
    let result = solve(&a, &b, tol());
    expect_two_loops(&result);
    expect_on_both(&a, &b, &result);
    let mut worst = 0.0_f64;
    for (turn, i) in [FRAC_PI_2, -FRAC_PI_2]
        .into_iter()
        .flat_map(|turn| (-60..=60).map(move |i| (turn, i)))
    {
        let u = (turn + (f64::from(i) / 60.0).powi(3) * FRAC_PI_2 - seams[0]).rem_euclid(TAU);
        for p in on_ruling(&a, &b, u).unwrap() {
            worst = worst.max(off_at(&result, u, p));
        }
    }
    worst
}

#[test]
fn p_curves_that_need_many_samples_leave_a_curve_near_the_exact_one() {
    // With `u` and `v` asked to one figure, a p-curve of the closest curve takes
    // over 10,000 samples here. It had no more, and the curve was loosened, to
    // over 1 and over 2 tolerances.
    for (radius, other, angle, apart, seams) in [
        (4.818, 4.821, 1.2, 0.0027, [4.3, 4.2]),
        (
            46.726_816_420_869_135,
            95.876_976_042_156_26,
            0.436_861_735_180_469,
            49.149_752_713_551_884,
            [0.0; 2],
        ),
    ] {
        let off = worst_of(radius, other, angle, apart, seams);
        assert!(off < tol().linear(), "{radius} {other}: {off}");
    }
}

#[test]
fn p_curves_that_need_many_knots_leave_a_curve_near_the_exact_one() {
    // Over 1,000 knots, without which the curve was over 20 tolerances off.
    let off = worst_of(200.0, 200.2, 0.02, 0.0, [0.0; 2]);
    assert!(off < tol().linear(), "{off}");
}

#[test]
fn a_curve_that_cannot_be_had_close_to_the_exact_one_is_loosened() {
    // Thin and nearly parallel: with half the tolerance to the exact curve
    // there is no fit within the knots, so the pair is solved only by the next
    // share, four tolerances.
    let seams = [0.735_907_118_094_252, 5.947_200_042_998_075];
    let off = worst_of(1.415, 1.559, 2.5e-3, 0.116_084_266_580_310_46, seams);
    assert!(off < 4.0 * tol().linear(), "{off}");
}

#[test]
fn radii_from_a_hundredth_of_a_millimetre_to_ten_metres() {
    for (radius, other, angle, apart, swapped) in [
        (1e-2, 5e-2, FRAC_PI_3, 0.01, true),
        (1e-2, 1e4, FRAC_PI_2, 300.0, true),
        // Their p-curves take seconds in a debug build, so one order only.
        (500.0, 1000.0, FRAC_PI_3, 100.0, false),
    ] {
        let reach = 2.0 * (radius + other) / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        let orders = both_ways(&a, &b);
        for (first, second) in orders.into_iter().take(if swapped { 2 } else { 1 }) {
            let result = solve(first, second, tol());
            expect_two_loops(&result);
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, tol().linear());
        }
    }
}

#[test]
fn close_radii_of_a_few_hundred_millimetres_are_not_refused() {
    // With `u` and `v` asked for to one figure, each p-curve here takes more
    // than 1,000 knots.
    let a = upright(0.0, 0.0, 300.0, FULL, (-1300.0, 1300.0));
    let b = slanted(300.3, FRAC_PI_2, 0.15, 1300.0);
    let result = solve(&a, &b, tol());
    expect_two_loops(&result);
    expect_on_both(&a, &b, &result);
    expect_all_rulings(&a, &b, &result, tol().linear());
}

#[test]
fn radii_too_large_to_round_well_are_a_typed_error() {
    // These round by more than the quarter of the tolerance that a fitted
    // curve keeps to both surfaces.
    let a = upright(0.0, 0.0, 1e8, FULL, (-6e8, 6e8));
    let b = slanted(2e8, FRAC_PI_2, 1e6, 6e8);
    let error = intersect_surfaces(&a, &b, tol()).unwrap_err();
    assert!(
        matches!(error, IntersectError::ToleranceNotMet { .. }),
        "{error:?}"
    );
}

#[test]
fn radii_whose_squares_overflow_are_a_typed_error() {
    // The height to each side of a ruling is the root of a product that is as
    // large as the square of the wider radius, which is finite up to 1.34e154.
    let overflow = IntersectError::Geometry(GeometryError::Overflow);
    for (radius, overflows) in [(6.70e153, false), (6.71e153, true), (1e300, true)] {
        let reach = 20.0 * radius;
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(2.0 * radius, 1.0, 0.0, reach);
        for (first, second) in both_ways(&a, &b) {
            let error = intersect_surfaces(first, second, tol()).unwrap_err();
            if overflows {
                assert_eq!(error, overflow, "{radius:e}");
            } else {
                assert!(
                    matches!(error, IntersectError::ToleranceNotMet { .. }),
                    "{radius:e}: {error:?}"
                );
            }
        }
    }
}

#[test]
fn cylinders_that_meet_are_not_empty_where_rims_cut_near_the_overflow_limit() {
    // Finding where a rim cuts a curve takes products several times the square
    // of the wider radius.
    let overflow = IntersectError::Geometry(GeometryError::Overflow);
    let cuts = [
        (FRAC_PI_2, (1.8, 1.9)),
        (FRAC_PI_2, (-0.5, 1.9)),
        (FRAC_PI_2, (1.75, 1.8)),
        (1.0, (1.5, 2.0)),
        (1.0, (2.0, 2.5)),
    ];
    for (angle, (low, high)) in cuts {
        for (radius, overflows) in [(5.5e153, false), (6.70e153, false), (6.71e153, true)] {
            let a = upright(0.0, 0.0, radius, FULL, (low * radius, high * radius));
            let b = slanted(2.0 * radius, angle, 0.0, 20.0 * radius);
            for (first, second) in both_ways(&a, &b) {
                let result = intersect_surfaces(first, second, tol());
                if overflows {
                    assert_eq!(result.unwrap_err(), overflow, "{radius:e} {low} {high}");
                } else {
                    assert!(
                        matches!(result, Err(IntersectError::ToleranceNotMet { .. })),
                        "{radius:e} {low} {high}: {result:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn axes_close_to_parallel_cross_in_two_curves_far_along_them() {
    for angle in [1e-2, 1e-3, 1e-4] {
        let reach = 3.0 / angle;
        let a = upright(0.0, 0.0, 1.0, FULL, (-reach, reach));
        let b = slanted(2.0, angle, 0.5, reach);
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, tol());
            expect_two_loops(&result);
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, tol().linear());
        }
    }
}

/// The cylinder of radius `radius` whose axis leans `lean` from z towards x
/// and passes through `(aside, 0, 0)`, between the two `heights` along it.
fn leaning(radius: f64, lean: f64, aside: f64, heights: (f64, f64)) -> Cylinder {
    let (sin, cos) = lean.sin_cos();
    let f = frame([aside, 0.0, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    cylinder(f, radius, FULL, heights)
}

#[test]
fn a_rim_cuts_the_curves_of_cylinders_that_lean_a_little() {
    // The height changes by about `1 / lean` millimetres for a millimetre
    // across, so an arc ends past a rim by far more than its angle rounds by.
    // The axes are `aside` apart at the height 0, where the circles cross.
    for lean in [3e-2, 3e-3, 2e-3, 1e-3, 1e-4] {
        for aside in [6.0, 9.0, 12.0] {
            // The rims of the thinner cut, then those of the wider: its
            // heights are reached by the thinner's curves a long way up.
            let cases = [((0.0, 100.0), (0.0, 300.0)), ((-2e5, 2e5), (0.0, 100.0))];
            for (of_thin, of_wide) in cases {
                let thin = upright(0.0, 0.0, 5.0, FULL, of_thin);
                let wide = leaning(10.0, lean, aside, of_wide);
                for (first, second) in both_ways(&thin, &wide) {
                    let result = checked(first, second);
                    assert!(!result.curves().is_empty(), "{lean} {aside}");
                    expect_on_both(&thin, &wide, &result);
                    expect_all_rulings(&thin, &wide, &result, tol().linear());
                }
            }
        }
    }
}

/// Two curves, each as long as the patches are tall and ending no more than
/// half the tolerance past a rim.
fn expect_long_arcs(a: &Cylinder, b: &Cylinder, result: &SurfaceIntersection) {
    assert_eq!(result.curves().len(), 2, "{result:?}");
    assert!(result.points().is_empty(), "{result:?}");
    let past = tol().linear() / 2.0 + 1e-8;
    for curve in result.curves() {
        let [start, end] = ends(curve);
        assert!((end - start).length() > 99.9999, "{result:?}");
        for p in [start, end] {
            for c in [a, b] {
                let height = (p - c.frame().origin()).dot(c.frame().z_axis());
                let v = c.v_domain();
                let over = (v.start() - height).max(height - v.end());
                assert!(over <= past, "{over}: {p:?}");
            }
        }
    }
}

#[test]
fn rims_a_little_apart_do_not_stretch_a_long_arc() {
    // Both stand about on the plane z = 0, 1 m from the origin, and their rims
    // cut each curve a tolerance or two apart.
    let (radius, other, at) = (10.0, 15.0, 1000.0);
    let thin = upright(at, 0.0, radius, FULL, (0.0, 100.0));
    for lean in [5e-7, 1e-6, 1e-5] {
        for aside in [6.0, 9.0, 12.0] {
            // From the thinner's axis towards the wider's to the curves.
            let towards = (aside * aside + radius * radius - other * other) / (2.0 * aside);
            for apart in [-1.8, -1.2, -0.6, 0.6, 1.2, 1.8] {
                let apart = apart * tol().linear();
                let foot = apart - (aside - towards) * lean;
                let wide = leaning(other, lean, at + aside, (foot, foot + 100.0));
                for (first, second) in both_ways(&thin, &wide) {
                    let result = checked(first, second);
                    expect_long_arcs(&thin, &wide, &result);
                    expect_on_both(&thin, &wide, &result);
                }
            }
        }
    }
}

#[test]
fn patches_that_end_a_little_apart_meet_only_within_the_tolerance() {
    // The wider ends below where the thinner starts, with `apart` of each curve
    // between their rims. Halfway along that it is half as far from both, which
    // is a touch if the whole is shorter than the tolerance.
    let (radius, other, at) = (10.0, 15.0, 1000.0);
    let thin = upright(at, 0.0, radius, FULL, (0.0, 100.0));
    let (lean, aside) = (1e-6, 9.0);
    let towards = (aside * aside + radius * radius - other * other) / (2.0 * aside);
    for (apart, points) in [(0.8, 2), (1.6, 0), (2.4, 0)] {
        let foot = -apart * tol().linear() - (aside - towards) * lean;
        let wide = leaning(other, lean, at + aside, (foot - 100.0, foot));
        for (first, second) in both_ways(&thin, &wide) {
            let result = solve(first, second, tol());
            let found = (result.curves().len(), result.points().len());
            assert_eq!(found, (0, points), "{apart}: {result:?}");
        }
    }
}

#[test]
fn pipes_standing_on_one_plane_with_a_slight_lean_are_solved() {
    let thin = upright(1000.0, 0.0, 10.0, FULL, (0.0, 100.0));
    for aside in 6..=22 {
        let wide = leaning(15.0, 1e-6, 1000.0 + f64::from(aside), (0.0, 100.0));
        let result = checked(&thin, &wide);
        assert_eq!(result.curves().len(), 2, "{aside}: {result:?}");
        expect_on_both(&thin, &wide, &result);
    }
}

#[test]
fn a_curve_that_stops_just_short_of_a_rim_touches_it_in_a_point() {
    // So close to parallel that rounding is over the tolerance, a curve that
    // turns back a little short of a rim is taken to reach it.
    let lean = 1e-4;
    let wide = leaning(15.0, lean, 9.0, (-1e6, 1e6));
    let whole = upright(0.0, 0.0, 10.0, FULL, (-1e6, 1e6));
    let (at, top) = [0.0, PI]
        .iter()
        .flat_map(|&u| on_ruling(&whole, &wide, u).unwrap().map(|p| (u, p.z)))
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap();
    for (short, points) in [(0.3, 1), (0.8, 1), (1.3, 0)] {
        let rim = top + short * tol().linear();
        let thin = upright(0.0, 0.0, 10.0, FULL, (rim, top + 100.0));
        for (first, second) in both_ways(&thin, &wide) {
            let result = solve(first, second, tol());
            let found = (result.curves().len(), result.points().len());
            assert_eq!(found, (0, points), "{short}: {result:?}");
        }
    }
    // Beside an end of the turn, a stretch is a curve while it is short and
    // both its ends are within the tolerance of the rim. Otherwise each end that
    // is that near is a point, also where the turn leaves out the place where
    // the curve turns back. A turn starts `from` radians from there and ends
    // `arc` tolerances of arc past it.
    let cases = [
        (0.8, -2.0, 1.2, (1, 0)),
        (0.99, -2.0, 1.9, (0, 1)),
        (0.8, -2.0, 3.0, (0, 2)),
        (0.8, -2.0, 7.0, (0, 1)),
        (0.95, 1.5e-6, 3.2, (0, 1)),
    ];
    for (short, from, arc, found) in cases {
        let turn = range(at + from, at + arc * tol().linear() / 10.0);
        let rim = top + short * tol().linear();
        let thin = upright(0.0, 0.0, 10.0, turn, (rim, top + 100.0));
        for (first, second) in both_ways(&thin, &wide) {
            let result = solve(first, second, tol());
            let got = (result.curves().len(), result.points().len());
            assert_eq!(got, found, "{short} {arc}: {result:?}");
        }
    }
}

#[test]
fn axes_just_past_the_parallel_limit_meet_nowhere_on_short_patches() {
    // Heights of 10 make the parallel limit an angle of about 1e-6, and the
    // curves of an angle just over it are about a million millimetres away.
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    let b = slanted(2.0, 2e-6, 0.5, 10.0);
    for (first, second) in both_ways(&a, &b) {
        let result = intersect_surfaces(first, second, tol()).unwrap();
        assert!(matches!(result, SurfaceIntersection::Empty), "{result:?}");
    }
}

#[test]
fn turns_a_few_ulps_short_of_whole_keep_the_curves_closed() {
    let short = range(1.0, 1.0 + TAU - 8.0 * f64::EPSILON);
    let a = upright(0.0, 0.0, 1.0, short, (-10.0, 10.0));
    let b = slanted(2.0, FRAC_PI_3, 0.5, 20.0);
    let b = cylinder(*b.frame(), 2.0, short, (-20.0, 20.0));
    for (first, second) in both_ways(&a, &b) {
        let result = checked(first, second);
        expect_two_loops(&result);
        expect_on_both(&a, &b, &result);
    }
}

#[test]
fn moving_both_cylinders_moves_the_curves() {
    let a = upright(0.0, 0.0, 2.0, FULL, (-20.0, 20.0));
    let b = slanted(3.0, FRAC_PI_3, 0.5, 20.0);
    let still = checked(&a, &b);
    let mut rng = Rng::new(1501);
    for case in 0..8 {
        let motion = rng.motion();
        let (p, q) = (moved(&a, &motion), moved(&b, &motion));
        let result = solve(&p, &q, tol());
        expect_two_loops(&result);
        check_intersection(&p, &q, &result, tol(), &CheckOptions::default());
        for curve in still.curves() {
            let domain = curve.curve.domain();
            for i in 0..=40 {
                let t = domain.start() + domain.length() * f64::from(i) / 40.0;
                let at = curve.curve.evaluate(t.min(domain.end())).unwrap();
                let at = motion.apply_point(at).unwrap();
                let off = distance_to(&result, at);
                assert!(off < tol().linear(), "{case}: {off}");
            }
        }
    }
}

#[test]
fn the_farthest_ruling_is_judged_against_the_tolerance_inside_the_wider() {
    // The ruling of the thinner farthest from the other axis is `apart + 1`
    // from it, and the wider has radius 2: the two curves need that to be the
    // tolerance or more inside (`<=`).
    let step = BINARY / 1024.0;
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    for (short, two) in [
        (BINARY + step, true),
        (BINARY, true),
        (BINARY - step, false),
    ] {
        let b = slanted(2.0, FRAC_PI_2, 1.0 - short, 10.0);
        for (first, second) in both_ways(&a, &b) {
            let result = intersect_surfaces(first, second, binary_tol());
            if two {
                let result = result.unwrap();
                expect_two_loops(&result);
                check_intersection(
                    first,
                    second,
                    &result,
                    binary_tol(),
                    &CheckOptions::default(),
                );
            } else {
                assert!(result.is_err(), "{short}: {result:?}");
            }
        }
    }
}

#[test]
fn a_thinner_cylinder_that_barely_stays_inside_keeps_two_curves() {
    // The two curves come within `2 sqrt(2 s g) / sin a` of each other, with
    // `g` the margin, and turn there within `sqrt(2 g / r)` radians.
    for (radius, other, angle) in [(1.0, 2.0, FRAC_PI_2), (1000.0, 2000.0, 1.0)] {
        let margin = 2.0 * tol().linear();
        let reach = 3.0 * other / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, other - radius - margin, reach);
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, tol());
            expect_two_loops(&result);
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, 2.0 * tol().linear());
        }
    }
}

#[test]
fn cylinders_the_tolerance_or_more_apart_do_not_meet() {
    let step = BINARY / 1024.0;
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    for (gap, empty) in [
        (BINARY + step, true),
        (BINARY, true),
        (BINARY - step, false),
    ] {
        let b = slanted(2.0, FRAC_PI_2, 3.0 + gap, 10.0);
        for (first, second) in both_ways(&a, &b) {
            let result = intersect_surfaces(first, second, binary_tol());
            match result {
                Ok(found) if empty => assert!(found.is_empty(), "{found:?}"),
                Err(IntersectError::SingularIntersection { .. }) if !empty => {}
                other => panic!("{gap}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_cylinder_thinner_than_the_tolerance_is_refused() {
    let a = upright(0.0, 0.0, 0.5 * BINARY, FULL, (-1.0, 1.0));
    let b = slanted(2.0, FRAC_PI_2, 0.0, 10.0);
    for (first, second) in both_ways(&a, &b) {
        assert_eq!(
            intersect_surfaces(first, second, binary_tol()).unwrap_err(),
            IntersectError::UnsupportedSurface
        );
    }
}

#[test]
fn the_curves_are_cut_to_both_turns_and_heights() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let part = |turn, height| cylinder(f, 1.0, turn, height);
    let base = slanted(2.0, FRAC_PI_3, 0.5, 20.0);
    let g = *base.frame();
    let cases = [
        // A part of the thinner's turn, across the seam of its angle.
        (part(range(-1.0, 1.5), (-10.0, 10.0)), base),
        // A part of its heights, which the curves enter and leave.
        (part(FULL, (1.5, 2.5)), base),
        // A part of the wider's turn and of its heights.
        (
            part(FULL, (-10.0, 10.0)),
            cylinder(g, 2.0, range(-0.5, 3.1), (-20.0, 20.0)),
        ),
        (
            part(FULL, (-10.0, 10.0)),
            cylinder(g, 2.0, FULL, (0.5, 1.5)),
        ),
        (
            part(range(0.5, 4.0), (-2.0, 3.0)),
            cylinder(g, 2.0, range(-2.0, 2.0), (-1.0, 2.0)),
        ),
    ];
    for (case, (a, b)) in cases.into_iter().enumerate() {
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert!(!result.curves().is_empty(), "{case}: {result:?}");
            assert!(result.curves().iter().all(|c| !c.closed), "{result:?}");
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, tol().linear());
            for curve in result.curves() {
                let domain = curve.curve.domain();
                for i in 0..=200 {
                    let t = domain.start() + domain.length() * f64::from(i) / 200.0;
                    let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
                    assert!(inside(&a, p, -1e-5) && inside(&b, p, -1e-5), "{t}: {p:?}");
                }
            }
        }
    }
}

#[test]
fn a_rim_of_the_wider_that_both_curves_graze_holds_two_points() {
    // At right angles the height along the axis of `b` is `-sin t` on both
    // curves, 1 at the most.
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    let whole = slanted(2.0, FRAC_PI_2, 0.5, 10.0);
    for (rim, curves, points) in [(1.0 - 1e-3, 2, 0), (1.0, 0, 2), (1.0 + 1e-3, 0, 0)] {
        let b = cylinder(*whole.frame(), 2.0, FULL, (rim, 5.0));
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert_eq!(result.curves().len(), curves, "{rim}: {result:?}");
            assert_eq!(result.points().len(), points, "{rim}: {result:?}");
            // The height along `b` is flat to the fourth order about where it
            // is the most, so the point is placed only roughly along the curve.
            for found in result.points() {
                assert!((found.point.x - 1.0).abs() < 1e-9, "{result:?}");
                let off = found.point.z.abs() - 3.75_f64.sqrt();
                assert!(off.abs() < 1e-4, "{result:?}");
            }
        }
    }
}

#[test]
fn an_end_of_the_turn_that_a_curve_only_grazes_holds_a_point_or_a_short_arc() {
    // The angle on `b` of the lower curve is `asin((cos t - 0.5) / 2)`, the
    // most at `t = 0`.
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    let whole = slanted(2.0, FRAC_PI_2, 0.5, 10.0);
    let edge = 0.25_f64.asin();
    for (start, curves, points) in [(edge - 1e-3, 1, 0), (edge, 0, 1), (edge + 1e-3, 0, 0)] {
        let b = cylinder(*whole.frame(), 2.0, range(start, 1.5), (-10.0, 10.0));
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert_eq!(result.curves().len(), curves, "{start}: {result:?}");
            assert_eq!(result.points().len(), points, "{start}: {result:?}");
            for found in result.points() {
                let at = Point3::new(0.0, 1.0, -(3.75_f64.sqrt()));
                assert!((found.point - at).length() < 1e-7, "{result:?}");
            }
        }
    }
}

#[test]
fn a_rim_beyond_rounding_above_the_curves_holds_nothing() {
    // The upper curve is highest at 2: a rim 1e-10 above that is far more than
    // rounding, which for these shapes is under 1e-12.
    let a = upright(0.0, 0.0, 1.0, FULL, (2.0 + 1e-10, 5.0));
    let b = slanted(2.0, FRAC_PI_2, 0.5, 10.0);
    for (first, second) in both_ways(&a, &b) {
        let result = intersect_surfaces(first, second, tol()).unwrap();
        assert!(matches!(result, SurfaceIntersection::Empty), "{result:?}");
    }
}

#[test]
fn a_rim_that_a_curve_only_grazes_holds_points_or_short_arcs() {
    // At right angles with the axes 0.5 apart, the upper curve is highest, 2
    // up, where `sin t = 0.5`: at two angles.
    let b = slanted(2.0, FRAC_PI_2, 0.5, 10.0);
    for (rim, curves, points) in [(2.0 - 1e-3, 2, 0), (2.0, 0, 2), (2.0 + 1e-3, 0, 0)] {
        let a = upright(0.0, 0.0, 1.0, FULL, (rim, 5.0));
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert_eq!(result.curves().len(), curves, "{rim}: {result:?}");
            assert_eq!(result.points().len(), points, "{rim}: {result:?}");
            for found in result.points() {
                assert!((found.point.z - 2.0).abs() < 1e-9, "{result:?}");
                assert!((found.point.y - 0.5).abs() < 1e-7, "{result:?}");
            }
        }
    }
}
