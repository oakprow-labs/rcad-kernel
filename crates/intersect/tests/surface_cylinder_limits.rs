//! Two cylinders at the limits of the rules: which way a coincident pair
//! faces, lines of pairs that are almost one surface, and coincidence judged
//! against dense samples of the patches.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, range, tol};
use crate::support::{CheckOptions, check_intersection};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, ends, solve};
use crate::surface_cylinder_sweeps::moved;
use crate::surface_cylinders::{FULL, both_ways, upright};
use geometry::{Cylinder, Line, ParameterRange, Point3, RigidTransform, Surface};
use numeric::Tolerance;
use rcad_intersect::{
    Contact, Facing, IntersectError, PointKind, SurfaceIntersection, intersect_surfaces,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, FRAC_PI_6, PI, TAU};

/// The facing and the deviation of a coincident result.
fn one_surface(result: &SurfaceIntersection) -> (Facing, f64) {
    let SurfaceIntersection::Coincident {
        facing, deviation, ..
    } = result
    else {
        panic!("{result:?}")
    };
    (*facing, *deviation)
}

#[test]
fn a_patch_along_the_outside_of_the_other_cylinder_faces_it() {
    // A strip touching the other cylinder from outside, and one inside it.
    for (radius, other, apart, half, facing) in [
        (2.0, 2.0, 4.0, 1e-3, Facing::Opposite),
        (1e4, 1e4, 2e4, 3e-5, Facing::Opposite),
        (2.0, 5.0, -3.0, 1e-3, Facing::Same),
    ] {
        let strip = upright(0.0, 0.0, radius, range(-half, half), (0.0, 3.0));
        let other = upright(apart, 0.0, other, FULL, (0.0, 3.0));
        let (found, deviation) = one_surface(&checked(&strip, &other));
        assert_eq!(found, facing, "{radius} {apart}");
        let swapped = one_surface(&solve(&other, &strip, tol()));
        assert_eq!(swapped, (facing, deviation), "{radius} {apart}");
    }
}

#[test]
fn lines_of_cylinders_that_are_almost_one_stay_at_the_heights_of_the_patch() {
    let mut rng = Rng::new(1403);
    // Radius, the difference of the radii, the distance of the axes, the
    // angle between them, how many lines there are and the height halfway up
    // the first patch, far above its origin in the last two.
    for (radius, difference, apart, lean, lines, middle) in [
        (9000.0, 6e-6, 1.2e-5, 0.0, 2, 0.0),
        (700.0, 9e-6, 1e-8, 5e-8, 1, 0.0),
        (9000.0, 6e-6, 1.2e-5, 0.0, 2, 1042.0),
        (700.0, 9e-6, 1e-8, 5e-8, 1, 1042.0),
    ] {
        let (low, high) = (middle - 42.0, middle + 42.0);
        let a = upright(0.0, 0.0, radius, FULL, (low, high));
        let (sin, cos) = f64::sin_cos(lean);
        let f = frame([apart, 0.0, middle], [sin, 0.0, cos], [cos, 0.0, -sin]);
        let b = cylinder(f, radius + difference, FULL, (-100.0, 100.0));
        for case in 0..50 {
            let motion = rng.motion();
            let (a, b) = (moved(&a, &motion), moved(&b, &motion));
            let f = a.frame();
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, tol());
                assert_eq!(result.curves().len(), lines, "{radius} {case}: {result:?}");
                for curve in result.curves() {
                    let mut heights = ends(curve).map(|p| (p - f.origin()).dot(f.z_axis()));
                    heights.sort_by(f64::total_cmp);
                    assert!(
                        (heights[0] - low).abs() < 1e-8 && (heights[1] - high).abs() < 1e-8,
                        "{radius} {case}: {heights:?}"
                    );
                }
            }
        }
    }
}

/// The largest distance from the patch to the carrier, over an even grid of
/// `around` by `along` steps of the patch.
fn sampled(patch: &Cylinder, carrier: &Cylinder, [around, along]: [u32; 2]) -> f64 {
    let (turn, heights) = (patch.u_domain(), patch.v_domain());
    let at = |d: ParameterRange, i: u32, n: u32| {
        (d.start() + d.length() * f64::from(i) / f64::from(n)).min(d.end())
    };
    let (origin, axis) = (carrier.frame().origin(), carrier.frame().z_axis());
    let mut worst: f64 = 0.0;
    for i in 0..=around {
        for j in 0..=along {
            let (u, v) = (at(turn, i, around), at(heights, j, along));
            let from = patch.evaluate(u, v).unwrap() - origin;
            worst = worst.max((from.cross(axis).length() - carrier.radius()).abs());
        }
    }
    worst
}

#[test]
fn a_lean_and_an_offset_together_are_judged_where_they_are_farthest() {
    // Each alone stays under the tolerance; together they pass it between the
    // angles towards the one and towards the other.
    let a = upright(0.0, 0.0, 1e4, FULL, (-0.02, 0.02));
    let (sin, cos) = 1.8e-9_f64.sqrt().sin_cos();
    let f = frame([0.0, 0.9e-5, 0.0], [sin, 0.0, cos], [0.0, 1.0, 0.0]);
    let b = cylinder(f, 1e4, FULL, (-0.02, 0.02));
    for (first, second) in both_ways(&a, &b) {
        assert!(sampled(first, second, [3600, 2]) > 1.1 * tol().linear());
        let result = intersect_surfaces(first, second, tol());
        assert!(
            !matches!(result, Ok(SurfaceIntersection::Coincident { .. })),
            "{result:?}"
        );
    }
}

#[test]
fn a_lean_across_the_frame_of_a_patch_is_judged_where_it_is_farthest() {
    // A lean 30 degrees from the first patch's x axis and an offset along its
    // y axis: the farthest point is between the two, and is found only with
    // both of the frame's axes.
    let large = 1e4;
    let a = upright(0.0, 0.0, large, FULL, (-0.001, 0.001));
    let (y, x) = FRAC_PI_6.sin_cos();
    for (share, one) in [(0.57, true), (0.63, false)] {
        let off = share * tol().linear();
        let angle = (2.0 * off / large).sqrt();
        let b = leaning([0.0, off, 0.0], angle, [x, y], large, 0.001);
        for (first, second) in both_ways(&a, &b) {
            let farthest = sampled(first, second, [3600, 2]);
            assert_eq!(farthest < tol().linear(), one, "{farthest}");
            let result = intersect_surfaces(first, second, tol());
            if one {
                let (_, deviation) = one_surface(&result.unwrap());
                assert!(
                    (deviation - farthest).abs() < 1e-9,
                    "{deviation} {farthest}"
                );
            } else {
                assert!(
                    !matches!(result, Ok(SurfaceIntersection::Coincident { .. })),
                    "{result:?}"
                );
            }
        }
    }
}

#[test]
fn the_nearest_point_of_an_end_of_the_turn_is_judged() {
    // A small patch inside a larger cylinder whose axis is square to its own:
    // farthest where an end of the turn comes nearest to that axis, between
    // the rims.
    let half = (2.0 * 0.9 * BINARY / 10.0).sqrt();
    let height = (8.0 * 20.0 * 0.5 * BINARY).sqrt();
    let a = upright(
        0.0,
        0.0,
        10.0,
        range(-half, half),
        (-height / 2.0, height / 2.0),
    );
    let f = frame([-10.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = cylinder(f, 20.0, FULL, (-30.0, 30.0));
    let expected = 10.0 * (1.0 - half.cos());
    for (first, second) in both_ways(&a, &b) {
        let (facing, deviation) = one_surface(&solve(first, second, binary_tol()));
        assert_eq!(facing, Facing::Same);
        assert!(
            (deviation - expected).abs() < 1e-12,
            "{deviation} {expected}"
        );
    }
}

#[test]
fn a_patch_that_reaches_the_other_axis_is_judged_there() {
    // A cylinder thinner than the tolerance, through a small patch and askew
    // to it: the patch is farthest from its surface on its axis.
    let half = 1.06 * BINARY;
    let a = upright(0.0, 0.0, 1.0, range(-half, half), (-half, half));
    let f = frame([1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [1.0, -1.0, 0.0]);
    let radius = 0.9 * BINARY;
    let b = cylinder(f, radius, FULL, (-1.0, 1.0));
    for (first, second) in both_ways(&a, &b) {
        let (_, deviation) = one_surface(&solve(first, second, binary_tol()));
        assert!((deviation - radius).abs() < 1e-7, "{deviation} {radius}");
    }
}

/// A strip of a large cylinder along a thin one that it touches from inside
/// (`side` 1) or outside (`side` -1), and how far its edges are from the thin
/// one: `|p - c|^2 = s^2 + 4 r d sin^2(u / 2)`, with `d` the distance of the
/// axes.
fn sliver(large: f64, thin: f64, side: f64, half: f64) -> (Cylinder, Cylinder, f64) {
    let apart = large - side * thin;
    let a = upright(0.0, 0.0, large, range(-half, half), (0.0, 1.0));
    let b = upright(apart, 0.0, thin, FULL, (0.0, 1.0));
    let beyond = 4.0 * large * apart * (half / 2.0).sin().powi(2);
    let farthest = beyond / ((thin * thin + beyond).sqrt() + thin);
    (a, b, farthest)
}

#[test]
fn a_sliver_of_a_large_cylinder_is_judged_against_a_thin_one() {
    let t = tol().linear();
    let mut rng = Rng::new(1409);
    let mut cases = vec![(8_446.341_169_021_074, 0.01, 6.193_809_276_684_329e-8)];
    for share in [0.9, 0.99, 1.01, 1.1].repeat(25) {
        let large = rng.between(8e3, 1e4);
        let thin = [0.01, 0.05][usize::from(rng.between(0.0, 1.0) < 0.5)];
        cases.push((large, thin, (2.0 * thin * share * t).sqrt() / large));
    }
    for (large, thin, half) in cases {
        for (side, facing) in [(1.0, Facing::Same), (-1.0, Facing::Opposite)] {
            let (a, b, farthest) = sliver(large, thin, side, half);
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, tol());
                if farthest < t {
                    let (found, deviation) = one_surface(&result);
                    assert_eq!(found, facing, "{large} {thin}");
                    let error = (deviation - farthest).abs();
                    assert!(error < 1e-10, "{large} {thin}: {deviation} {farthest}");
                } else {
                    assert!(
                        !matches!(result, SurfaceIntersection::Coincident { .. }),
                        "{large} {thin} {farthest}: {result:?}"
                    );
                }
            }
        }
    }
}

/// Thin rings on a large cylinder that leans and is off by about the
/// tolerance, and small patches against another cylinder at any lean, outside
/// it or inside.
fn nearly_along(rng: &mut Rng, case: u32) -> (Cylinder, Cylinder) {
    let t = tol().linear();
    if case.is_multiple_of(2) {
        let radius = 10.0_f64.powf(rng.between(0.0, 4.0));
        let height = rng.between(0.02, 0.2);
        let (sin, cos) = (2.0 * t * rng.between(0.0, 1.5) / radius).sqrt().sin_cos();
        let (off, towards) = (rng.between(0.0, 1.5) * t, rng.between(0.0, TAU));
        let a = upright(0.0, 0.0, radius, FULL, (0.0, height));
        let origin = [off * towards.cos(), off * towards.sin(), 0.0];
        let f = frame(origin, [sin, 0.0, cos], [0.0, 1.0, 0.0]);
        let other = radius + rng.between(-0.5, 0.5) * t;
        (a, cylinder(f, other, FULL, (0.0, height)))
    } else {
        let radius = 10.0_f64.powf(rng.between(-0.3, 4.0));
        let other = 10.0_f64.powf(rng.between(-0.3, 4.0));
        let side = if case % 4 == 1 { 1.0 } else { -1.0 };
        let (sin, cos) = rng.between(-FRAC_PI_2, FRAC_PI_2).sin_cos();
        let size = |rng: &mut Rng| 10.0_f64.powf(rng.between(-3.7, -1.3));
        let (width, height) = (size(rng), size(rng));
        let half = width / radius / 2.0;
        let origin = [other - side * radius + rng.between(-t, t), 0.0, 0.0];
        let f = frame(origin, [0.0, sin, cos], [side, 0.0, 0.0]);
        let a = cylinder(f, radius, range(-half, half), (-height / 2.0, height / 2.0));
        let b = upright(0.0, 0.0, other, FULL, (-10.0, 10.0));
        (a, b)
    }
}

#[test]
fn coincidence_is_what_dense_samples_of_the_patches_say() {
    let mut rng = Rng::new(1404);
    // What the samples may fall short of the farthest point by.
    let margin = 1e-7;
    let t = tol().linear();
    for case in 0..400 {
        let (a, b) = nearly_along(&mut rng, case);
        let (a, b) = if case % 8 < 4 {
            let motion = rng.motion();
            (moved(&a, &motion), moved(&b, &motion))
        } else {
            (a, b)
        };
        let samples = if case.is_multiple_of(2) {
            [2000, 4]
        } else {
            [100, 100]
        };
        let [one, two] = [(&a, &b), (&b, &a)].map(|(p, c)| sampled(p, c, samples));
        let result = intersect_surfaces(&a, &b, tol());
        let Ok(SurfaceIntersection::Coincident {
            facing, deviation, ..
        }) = result
        else {
            assert!(one.min(two) > t - margin, "{case}: {one} {two} {result:?}");
            continue;
        };
        let measured = if one < t - margin { one } else { two };
        assert!(one.min(two) < t + margin, "{case}: {one} {two}");
        assert!(deviation < t, "{case}: {deviation}");
        let near_the_limit = (one - t).abs() <= margin;
        assert!(
            near_the_limit || (deviation - measured).abs() < margin,
            "{case}: {deviation} {one} {two}"
        );
        let (u, v) = (a.u_domain(), a.v_domain());
        let p = a.evaluate(u.start(), v.start()).unwrap();
        let from = p - b.frame().origin();
        let axis = b.frame().z_axis();
        let out = (from - axis * from.dot(axis)).normalized().unwrap();
        let dot = a.normal(u.start(), v.start()).unwrap().dot(out);
        if dot.abs() > 0.9 {
            assert_eq!(dot > 0.0, facing == Facing::Same, "{case}: {dot}");
        }
    }
}

/// The cylinder of radius `radius` about the axis through `origin` that leans
/// `angle` from the z axis towards `(x, y)`, between the heights `-reach` and
/// `reach`.
fn leaning(origin: [f64; 3], angle: f64, [x, y]: [f64; 2], radius: f64, reach: f64) -> Cylinder {
    let (sin, cos) = angle.sin_cos();
    let f = frame(origin, [sin * x, sin * y, cos], [y, -x, 0.0]);
    cylinder(f, radius, FULL, (-reach, reach))
}

fn are_lines(result: &SurfaceIntersection, contacts: &[Contact]) {
    let found: Vec<Contact> = result.curves().iter().map(|c| c.contact).collect();
    assert_eq!(found, contacts, "{result:?}");
    assert!(
        result
            .curves()
            .iter()
            .all(|c| c.curve.as_any().is::<Line>())
    );
}

/// Two arcs of the one loop that cylinders with axes that lean meet in.
fn are_fitted(result: &SurfaceIntersection) {
    assert_eq!(result.curves().len(), 2, "{result:?}");
    for curve in result.curves() {
        assert!(!curve.curve.as_any().is::<Line>() && !curve.closed);
        assert_eq!(curve.contact, Contact::Transversal);
    }
}

#[test]
fn the_axes_are_parallel_under_the_tolerance_and_not_at_it() {
    let a = upright(0.0, 0.0, 2.0, FULL, (-1.5, 1.5));
    let b = leaning([4.0, 0.0, 0.0], 1e-5, [0.0, 1.0], 3.0, 1.5);
    // `s (h + s d)`, with the shorter height and the larger diameter.
    let sine = a.frame().z_axis().cross(b.frame().z_axis()).length();
    let at = sine * (3.0 + sine * 6.0);
    for (first, second) in both_ways(&a, &b) {
        let above = Tolerance::new(f64::from_bits(at.to_bits() + 1), 1e-11).unwrap();
        are_lines(&solve(first, second, above), &[Contact::Transversal; 2]);
        let exactly = Tolerance::new(at, 1e-11).unwrap();
        are_fitted(&solve(first, second, exactly));
    }
}

#[test]
fn a_lean_that_flattens_a_wide_cross_section_is_not_parallel() {
    // The height alone would let the lean pass; the diameter does not. Parallel
    // axes would give two lines, 4 m to each side, where the lean has moved the
    // patches past each other.
    let a = upright(0.0, 0.0, 1e4, FULL, (-0.05, 0.05));
    let b = leaning([1.2e4, 0.0, 0.0], 3e-5, [0.0, 1.0], 5e3, 0.05);
    for (first, second) in both_ways(&a, &b) {
        let result = solve(first, second, tol());
        assert!(matches!(result, SurfaceIntersection::Empty), "{result:?}");
    }
}

#[test]
fn the_gap_of_parallel_axes_is_judged_halfway_along() {
    // The axes near or part along the height, by 0.4 of the tolerance to each
    // side of halfway.
    let a = upright(0.0, 0.0, 2.0, FULL, (-5.0, 5.0));
    for towards in [1.0, -1.0] {
        for (gap, expected) in [(0.7, &[Contact::Tangent][..]), (1.3, &[])] {
            let apart = 5.0 + gap * BINARY;
            let b = leaning([apart, 0.0, 0.0], 0.08 * BINARY, [towards, 0.0], 3.0, 5.0);
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, binary_tol());
                are_lines(&result, expected);
            }
        }
    }
}

#[test]
fn the_gap_is_judged_halfway_along_where_both_patches_reach() {
    // The patches share the heights 8 to 10. The axes near or part by 0.2 of
    // the tolerance for each millimetre up, so that the gap halfway along the
    // first patch alone is on the other side of the tolerance.
    let a = upright(0.0, 0.0, 2.0, FULL, (0.0, 10.0));
    let slope = 0.2 * BINARY;
    for (slope, gap, expected) in [(-slope, 0.7, &[Contact::Tangent][..]), (slope, 1.3, &[])] {
        let apart = 5.0 + gap * BINARY + 0.5 * slope;
        let towards = [slope.signum(), 0.0];
        let b = leaning([apart, 0.0, 9.5], slope.abs().atan(), towards, 3.0, 1.5);
        for (first, second) in both_ways(&a, &b) {
            are_lines(&solve(first, second, binary_tol()), expected);
        }
    }
}

#[test]
fn a_rim_that_two_cylinders_share_stays_two_points_when_both_are_moved() {
    let a = upright(0.0, 0.0, 3.0, FULL, (0.0, 3.0));
    let b = upright(5.0, 0.0, 4.0, FULL, (3.0, 5.0));
    let mut rng = Rng::new(1410);
    for case in 0..40 {
        let motion = rng.motion();
        let (a, b) = (moved(&a, &motion), moved(&b, &motion));
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, tol());
            assert!(result.curves().is_empty(), "{case}: {result:?}");
            assert_eq!(result.points().len(), 2, "{case}: {result:?}");
            for y in [2.4, -2.4] {
                let at = motion.apply_point(Point3::new(1.8, y, 3.0)).unwrap();
                let near = |p: Point3| (p - at).length() < 1e-9;
                let found = result.points().iter().any(|found| near(found.point));
                assert!(found, "{case}: {result:?}");
            }
        }
    }
}

#[test]
fn the_smaller_radius_under_the_tolerance_has_no_ellipses() {
    // Radii less than the tolerance apart, the smaller just under, at and
    // just over it.
    let step = BINARY / 1024.0;
    let (sin, cos) = FRAC_PI_3.sin_cos();
    let f = frame([0.0; 3], [sin, 0.0, cos], [cos, 0.0, -sin]);
    for (thinner, thin) in [
        (BINARY - step, true),
        (BINARY, false),
        (BINARY + step, false),
    ] {
        let a = upright(0.0, 0.0, thinner, FULL, (-1.0, 1.0));
        let b = cylinder(f, thinner + 2.0 * step, FULL, (-1.0, 1.0));
        for (first, second) in both_ways(&a, &b) {
            let result = intersect_surfaces(first, second, binary_tol());
            match result {
                Err(IntersectError::UnsupportedSurface) if thin => {}
                Ok(_) if !thin => {}
                other => panic!("{thinner}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_line_of_two_cylinders_has_its_parameter_0_halfway_along() {
    let a = upright(0.0, 0.0, 3.0, FULL, (1.0, 7.0));
    let b = upright(5.0, 0.0, 4.0, FULL, (-1.0, 5.0));
    for (first, second) in both_ways(&a, &b) {
        let result = checked(first, second);
        assert_eq!(result.curves().len(), 2, "{result:?}");
        for curve in result.curves() {
            let domain = curve.curve.domain();
            assert_eq!((domain.start(), domain.end()), (-2.0, 2.0), "{result:?}");
        }
    }
}

#[test]
fn a_line_of_a_flat_cut_is_kept_as_far_past_a_turn_as_rounding_moves_it() {
    // The circles cross at an angle of 1e-5: rounding moves the lines 1e5
    // times as far as it does the shapes.
    let (radius, apart) = (100.0, 1e-3);
    let x: f64 = apart / 2.0;
    let angle = (radius * radius - x * x).sqrt().atan2(x);
    let turn = range(angle + 1e-10, angle + 1.0);
    let a = upright(0.0, 0.0, radius, turn, (0.0, 3.0));
    let b = upright(apart, 0.0, radius, FULL, (0.0, 3.0));
    for (first, second) in both_ways(&a, &b) {
        let result = solve(first, second, tol());
        are_lines(&result, &[Contact::Transversal]);
    }
}

#[test]
fn a_touching_line_of_almost_one_pair_moves_with_the_shapes() {
    // The axes meet halfway along, where nothing says on which side the line
    // is but the first cylinder's frame.
    let mut rng = Rng::new(1405);
    let a = upright(0.0, 0.0, 2.0, FULL, (-3.0, 3.0));
    // The second's origin is not where the axes meet, so that moving the two
    // leaves rounding between them there.
    let (sin, cos) = (0.15 * BINARY).sin_cos();
    let f = frame([-sin, 0.0, -cos], [sin, 0.0, cos], [0.0, 1.0, 0.0]);
    let b = cylinder(f, 2.0 + 0.8 * BINARY, FULL, (-3.0, 5.0));
    let at_rest = solve(&a, &b, binary_tol());
    are_lines(&at_rest, &[Contact::Tangent]);
    let [curve] = at_rest.curves() else {
        unreachable!()
    };
    // Away from the side that the first cylinder's `x` axis points to,
    // halfway between the circles there.
    for p in ends(curve) {
        let x = -(2.0 + 0.4 * BINARY);
        assert!((p.x - x).hypot(p.y) < 1e-8, "{p:?}");
    }
    for _ in 0..20 {
        let motion = rng.motion();
        let expected = ends(curve).map(|p| motion.apply_point(p).unwrap());
        let found = solve(&moved(&a, &motion), &moved(&b, &motion), binary_tol());
        assert_same_ends(&all_ends(&found), &[expected], BINARY);
    }
}

#[test]
fn one_axis_has_the_deviation_of_its_radii_alone_wherever_it_is() {
    let mut rng = Rng::new(1406);
    let a = upright(0.0, 0.0, 2.0, FULL, (0.0, 3.0));
    let f = frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [0.6, 0.8, 0.0]);
    let b = cylinder(f, 2.0, FULL, (0.0, 3.0));
    for _ in 0..20 {
        let motion = rng.motion();
        let found = solve(&moved(&a, &motion), &moved(&b, &motion), tol());
        let (_, deviation) = one_surface(&found);
        assert!(deviation < 1e-14, "{deviation}");
    }
}

#[test]
fn a_long_ellipse_is_placed_only_while_its_reach_rounds_under_the_tolerance() {
    // `64 EPSILON` times the major radius `r / sin(a / 2)`, just under and
    // just over. The patches are short, so that their p-curves alone would be
    // within the tolerance at both.
    let limit = tol().linear() / (64.0 * f64::EPSILON);
    for (share, placed) in [(0.9, true), (1.1, false)] {
        let a = upright(0.0, 0.0, 2.0, FULL, (-5e3, 5e3));
        let angle = 2.0 * (2.0 / (share * limit)).asin();
        let b = leaning([0.0; 3], angle, [1.0, 0.0], 2.0, 5e3);
        for (first, second) in both_ways(&a, &b) {
            match intersect_surfaces(first, second, tol()) {
                Ok(found) if placed => assert!(!found.curves().is_empty(), "{found:?}"),
                Err(IntersectError::ToleranceNotMet { .. }) if !placed => {}
                other => panic!("{share}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_long_ellipse_that_misses_the_patches_leaves_the_result_empty() {
    // The long ellipse of the test above that is not placed, on patches that
    // hold no part of it and none of the short one.
    let share = 1.1;
    let limit = tol().linear() / (64.0 * f64::EPSILON);
    let angle = 2.0 * (2.0 / (share * limit)).asin();
    let a = upright(0.0, 0.0, 2.0, range(-0.5, 0.5), (1.0, 5e3));
    let b = leaning([0.0; 3], angle, [1.0, 0.0], 2.0, 5e3);
    for (first, second) in both_ways(&a, &b) {
        let result = intersect_surfaces(first, second, tol());
        assert!(
            matches!(&result, Ok(found) if found.is_empty()),
            "{result:?}"
        );
    }
}

#[test]
fn a_turn_narrower_than_the_miss_is_found_about_the_cylinders_own_axis() {
    // The ellipses are centred half the miss from each axis, so that the angle
    // about their centre is further from that about the axis than the turn is
    // long.
    let (sin, cos) = FRAC_PI_3.sin_cos();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let turn = range(0.5 - 2.5e-5, 0.5 + 2.5e-5);
    let a = cylinder(f, 2.0, turn, (-9.0, 9.0));
    let f = frame([0.0, 0.9 * BINARY, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    let b = cylinder(f, 2.0, FULL, (-9.0, 9.0));
    for (first, second) in both_ways(&a, &b) {
        let result = solve(first, second, binary_tol());
        assert!(result.curves().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 2, "{result:?}");
        for found in result.points() {
            assert_eq!(found.kind, PointKind::Isolated);
            let angle = found.point.y.atan2(found.point.x);
            assert!((angle - 0.5).abs() < 2.5e-5 + 1e-12, "{angle}");
        }
    }
}

/// Two cylinders of one radius about axes that are 0.8 of the tolerance apart
/// halfway up and part by 0.9 of it over the height: not one surface, and a
/// cut by less than the tolerance.
fn equal_pair(radius: f64, height: f64, turn: ParameterRange) -> (Cylinder, Cylinder) {
    let t = tol().linear();
    let a = upright(0.0, 0.0, radius, turn, (0.0, height));
    let (sin, cos) = (0.9 * t / height).sin_cos();
    let f = frame([0.35 * t, 0.0, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    (a, cylinder(f, radius, turn, (0.0, height)))
}

/// The lines along the z axis through these points, between the heights 0 and
/// `height`.
fn standing(at: &[[f64; 2]], height: f64) -> Vec<[Point3; 2]> {
    let line = |[x, y]: &[f64; 2]| [0.0, height].map(|z| Point3::new(*x, *y, z));
    at.iter().map(line).collect()
}

#[test]
fn equal_radii_that_cut_by_less_than_the_tolerance_move_with_the_shapes() {
    let mut rng = Rng::new(1407);
    let t = tol().linear();
    // The circles cross square to the axes' offset. Rounding turns that
    // direction by more the further out the shapes are, and a wide cylinder
    // carries its lines further for it.
    // The last pair is barely wider than the tolerance: its lines are less
    // than two tolerances apart, and one line between them would still have a
    // side.
    for (radius, height, within) in [
        (2.0, 3.0, t),
        (2.0, 100.0, t),
        (50.0, 100.0, 1e-3),
        (1.05 * t, 3.0, t),
    ] {
        let (a, b) = equal_pair(radius, height, FULL);
        let x = 0.4 * t;
        let y = ((radius - x) * (radius + x)).sqrt();
        let expected = standing(&[[x, y], [x, -y]], height);
        let at_rest = solve(&a, &b, tol());
        are_lines(&at_rest, &[Contact::Transversal; 2]);
        assert_same_ends(&all_ends(&at_rest), &expected, t);
        on_both(&at_rest, &a, &b);
        // The checker cannot measure cylinders so thin.
        if radius > 1.0 {
            check_intersection(&a, &b, &at_rest, tol(), &CheckOptions::default());
        }
        let half_turn = frame([0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
        let motions = std::iter::once(RigidTransform::new(half_turn));
        for motion in motions.chain((0..50).map(|_| rng.motion())) {
            let moved_to = |p: Point3| motion.apply_point(p).unwrap();
            let expected: Vec<_> = expected.iter().map(|l| l.map(moved_to)).collect();
            let (a, b) = (moved(&a, &motion), moved(&b, &motion));
            for (first, second) in both_ways(&a, &b) {
                let found = solve(first, second, tol());
                assert_same_ends(&all_ends(&found), &expected, within);
                on_both(&found, &a, &b);
            }
        }
    }
}

#[test]
fn equal_radii_on_strips_that_miss_the_cut_touch_on_the_side_of_the_strips() {
    // Neither line of the cut, square to the offset, is on the strips.
    for (middle, x) in [(0.0, 2.0), (PI, -2.0)] {
        let (a, b) = equal_pair(2.0, 3.0, range(middle - 0.1, middle + 0.1));
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, tol());
            are_lines(&result, &[Contact::Tangent]);
            assert_same_ends(
                &all_ends(&result),
                &standing(&[[x, 0.0]], 3.0),
                tol().linear(),
            );
            on_both(&result, &a, &b);
        }
    }
    // Half a turn has one line of the cut, and that is the result.
    let (a, b) = equal_pair(2.0, 3.0, range(0.0, PI));
    let result = checked(&a, &b);
    are_lines(&result, &[Contact::Transversal]);
    assert_same_ends(
        &all_ends(&result),
        &standing(&[[0.0, 2.0]], 3.0),
        tol().linear(),
    );
}

#[test]
fn the_side_towards_the_second_axis_touches_under_the_tolerance_and_not_at_it() {
    // Radii an eighth of the tolerance apart. Halfway up, the surfaces are
    // that and the distance of the axes apart towards the second axis, and
    // the distance of the axes less that away from it. The second axis leans
    // so that they are not one surface on either side.
    let step = BINARY / 1024.0;
    let (radius, difference) = (2.0, 0.125 * BINARY);
    let line: &[Contact] = &[Contact::Tangent];
    for (between, expected) in [(BINARY - step, line), (BINARY, &[]), (BINARY + step, &[])] {
        let apart = between - difference;
        let origin = [apart, 0.0, 1.5];
        let b = leaning(origin, 0.25 * BINARY, [1.0, 0.0], radius + difference, 1.5);
        for (middle, x, expected) in [
            (0.0, radius + between / 2.0, expected),
            (PI, (apart - difference) / 2.0 - radius, line),
        ] {
            let turn = range(middle - 0.1, middle + 0.1);
            let a = upright(0.0, 0.0, radius, turn, (0.0, 3.0));
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, binary_tol());
                are_lines(&result, expected);
                // The rims of the second lean, so that the heights of the
                // ends are not compared.
                for p in all_ends(&result).concat() {
                    assert!((p.x - x).hypot(p.y) < 1e-8, "{p:?} {x}");
                }
            }
        }
    }
}

#[test]
fn a_patch_that_the_surfaces_miss_on_that_side_gets_nothing() {
    // A quarter turn towards the second axis, which is 1.6 and 2.3 tolerances
    // from the other cylinder halfway round.
    let a = upright(0.0, 0.0, 50.0, range(-FRAC_PI_4, FRAC_PI_4), (0.0, 100.0));
    for apart in [8.001e-6, 1.5e-5] {
        let b = upright(apart, 0.0, 50.0 + 8e-6, FULL, (0.0, 100.0));
        for (first, second) in both_ways(&a, &b) {
            let result = intersect_surfaces(first, second, tol());
            assert!(
                matches!(&result, Ok(found) if found.is_empty()),
                "{apart}: {result:?}"
            );
        }
    }
}

#[test]
fn equal_radii_apart_by_their_sum_or_cut_within_rounding_touch_along_one_line() {
    // Outside each other the line is halfway between the axes, whichever
    // cylinder is first.
    let a = upright(0.0, 0.0, 2.0, FULL, (0.0, 3.0));
    let apart = 4.0 - 0.5 * BINARY;
    let b = upright(apart, 0.0, 2.0, FULL, (0.0, 3.0));
    for (first, second) in both_ways(&a, &b) {
        let result = solve(first, second, binary_tol());
        are_lines(&result, &[Contact::Tangent]);
        let expected = standing(&[[apart / 2.0, 0.0]], 3.0);
        assert_same_ends(&all_ends(&result), &expected, 1e-12);
    }
    // A cut of 1e-14 is under what the distances of shapes this size round by.
    let difference = 0.8 * tol().linear();
    let b = upright(difference + 1e-14, 0.0, 2.0 + difference, FULL, (0.0, 3.0));
    for (first, second) in both_ways(&a, &b) {
        are_lines(&solve(first, second, tol()), &[Contact::Tangent]);
    }
}

#[test]
fn radii_under_the_tolerance_apart_are_one_radius_for_a_shallow_cut() {
    let step = BINARY / 1024.0;
    let cases = [
        (BINARY - step, &[Contact::Transversal; 2][..]),
        (BINARY, &[Contact::Tangent]),
        (BINARY + step, &[Contact::Tangent]),
    ];
    for (difference, expected) in cases {
        let a = upright(0.0, 0.0, 2.0, FULL, (0.0, 3.0));
        // A cut half the tolerance deep, and none: the smaller circle then
        // touches from inside, on the side away from the larger's axis.
        for (depth, expected) in [(0.5 * BINARY, expected), (0.0, &[Contact::Tangent])] {
            let b = upright(difference + depth, 0.0, 2.0 + difference, FULL, (0.0, 3.0));
            for (first, second) in both_ways(&a, &b) {
                are_lines(&solve(first, second, binary_tol()), expected);
            }
        }
    }
}

#[test]
fn a_very_thin_pair_of_one_radius_has_one_line_for_a_cut_under_the_tolerance() {
    // Radii of 0.01 mm that are 0.9 of the tolerance apart, cut 1e-12 mm deep:
    // the lines of the cut are half a tolerance from the touching line, on the
    // side away from the axis of the larger radius.
    let (radius, difference) = (0.01, 9e-6);
    let apart = difference + 1e-12;
    let a = upright(0.0, 0.0, radius, FULL, (0.0, 3.0));
    let b = upright(apart, 0.0, radius + difference, FULL, (0.0, 3.0));
    let at = -(2.0 * radius + difference - apart) / 2.0;
    for (first, second) in both_ways(&a, &b) {
        let result = checked(first, second);
        are_lines(&result, &[Contact::Tangent]);
        assert_same_ends(&all_ends(&result), &standing(&[[at, 0.0]], 3.0), 1e-12);
    }
    // A patch that holds a line of the cut and not the touching line keeps it.
    let a = upright(0.0, 0.0, radius, range(PI + 2e-4, TAU + 0.5), (0.0, 3.0));
    for (first, second) in both_ways(&a, &b) {
        are_lines(&solve(first, second, tol()), &[Contact::Transversal]);
    }
}

#[test]
fn lines_of_a_cut_of_one_radius_are_one_under_the_tolerance_and_not_at_it() {
    // Radii of 6825 and 7930 units with the axes 1135 apart: two right
    // triangles share the side of 1680, so the lines of the cut are that far
    // to each side of the plane through the axes, and 195 from the touching
    // line along it.
    let unit = 1.0 / f64::from(1_u32 << 20);
    let (r, s, apart) = (6825.0 * unit, 7930.0 * unit, 1135.0 * unit);
    // As they are worked out, to the last bit.
    let factors = [
        r + s - apart,
        apart - (s - r),
        apart + r + s,
        apart + (s - r),
    ];
    let half = factors.map(f64::sqrt).iter().product::<f64>() / (2.0 * apart);
    assert!((half - 1680.0 * unit).abs() < 1e-9 * unit, "{half}");
    let from = (195.0 * unit).hypot(half);
    let a = upright(0.0, 0.0, r, FULL, (0.0, 3.0));
    let b = upright(apart, 0.0, s, FULL, (0.0, 3.0));
    let touching = standing(&[[-6810.0 * unit, 0.0]], 3.0);
    let crossing = standing(&[[-6615.0 * unit, half], [-6615.0 * unit, -half]], 3.0);
    let next = |to: i64| f64::from_bits(from.to_bits().checked_add_signed(to).unwrap());
    let with = |linear| Tolerance::new(linear, 1e-11).unwrap();
    for (linear, one) in [(next(-1), false), (from, false), (next(1), true)] {
        let (contacts, expected): (&[Contact], _) = if one {
            (&[Contact::Tangent], &touching)
        } else {
            (&[Contact::Transversal; 2], &crossing)
        };
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, with(linear));
            are_lines(&result, contacts);
            assert_same_ends(&all_ends(&result), expected, 1e-12);
        }
    }
    // The one line moves with the shapes.
    let mut rng = Rng::new(1411);
    for _ in 0..20 {
        let motion = rng.motion();
        let moved_to = |p: Point3| motion.apply_point(p).unwrap();
        let expected: Vec<_> = touching.iter().map(|l| l.map(moved_to)).collect();
        let (a, b) = (moved(&a, &motion), moved(&b, &motion));
        for (first, second) in both_ways(&a, &b) {
            let found = solve(first, second, with(1.01 * from));
            are_lines(&found, &[Contact::Tangent]);
            assert_same_ends(&all_ends(&found), &expected, 1e-7);
        }
    }
}

#[test]
fn a_touching_line_inside_stands_for_lines_far_from_it() {
    // One circle inside the other and cutting it by 0.9 of the tolerance: the
    // lines of the cut are 134 mm to each side of the one returned.
    let (radius, other) = (9999.9, 1e4);
    let apart = other - radius + 0.9 * tol().linear();
    let a = upright(0.0, 0.0, radius, FULL, (0.0, 3.0));
    let b = upright(-apart, 0.0, other, FULL, (0.0, 3.0));
    let x = (other * other - radius * radius - apart * apart) / (2.0 * apart);
    let y = ((radius - x) * (radius + x)).sqrt();
    assert!((y - 134.0).abs() < 1.0, "{y}");
    for (first, second) in both_ways(&a, &b) {
        // The checker would miss the lines of the cut.
        let result = solve(first, second, tol());
        are_lines(&result, &[Contact::Tangent]);
        for p in all_ends(&result).concat() {
            assert!(p.y.abs() < 1e-9, "{p:?}");
        }
    }
}

/// How far `p` is from the carrier of `c`.
fn off_carrier(c: &Cylinder, p: Point3) -> f64 {
    let from = p - c.frame().origin();
    (from.cross(c.frame().z_axis()).length() - c.radius()).abs()
}

/// The ends of the curves and the points of the result are on both carriers.
fn on_both(result: &SurfaceIntersection, a: &Cylinder, b: &Cylinder) {
    let ends = all_ends(result).concat().into_iter();
    for p in ends.chain(result.points().iter().map(|found| found.point)) {
        for carrier in [a, b] {
            let off = off_carrier(carrier, p);
            assert!(off < tol().linear(), "{off}: {a:?} {b:?}");
        }
    }
}

/// Two full cylinders with exactly parallel axes `apart` along x, the second
/// between these heights: how many lines and points they give, all on both.
fn lines_and_points(radii: [f64; 2], apart: f64, heights: (f64, f64)) -> [(usize, usize); 2] {
    let a = upright(0.0, 0.0, radii[0], FULL, (0.0, 10.0));
    let b = upright(apart, 0.0, radii[1], FULL, heights);
    both_ways(&a, &b).map(|(first, second)| {
        let result = solve(first, second, tol());
        on_both(&result, &a, &b);
        (result.curves().len(), result.points().len())
    })
}

#[test]
fn lines_of_large_cylinders_of_nearly_one_radius_are_on_both() {
    let pairs = [
        ([7_000.0, 7_000.000_01], 2.5e-5),
        (
            [8_732.551_123_366_931, 8_732.551_138_541_727],
            2.552_280_892_638_703_3e-5,
        ),
    ];
    for (radii, apart) in pairs {
        assert_eq!(lines_and_points(radii, apart, (0.0, 10.0)), [(2, 0); 2]);
        // A shared rim: the two lines of the cut are two points.
        assert_eq!(lines_and_points(radii, apart, (10.0, 20.0)), [(0, 2); 2]);
    }
    // Radii of 3 to 10 m, differences of 5e-6 to 3e-4 mm and cuts of 1 to 5
    // tolerances.
    let mut rng = Rng::new(1408);
    for _ in 0..200 {
        let radius = rng.between(3162.0, 1e4);
        let difference = 10.0_f64.powf(rng.between(-5.3, -3.5));
        let apart = difference + rng.between(1.0, 5.0) * tol().linear();
        let radii = [radius, radius + difference];
        assert_eq!(lines_and_points(radii, apart, (0.0, 10.0)), [(2, 0); 2]);
        assert_eq!(lines_and_points(radii, apart, (10.0, 20.0)), [(0, 2); 2]);
    }
}

#[test]
fn an_arc_that_ends_just_short_of_a_crossing_goes_through_it() {
    // Two cylinders of radius 2 at right angles: the ellipses cross at
    // `(0, 2, 0)` and `(0, -2, 0)`, and the turn of the first stops 0.7 of the
    // tolerance of each arc short of both.
    let t = tol().linear();
    let short = 0.25 * t;
    let turn = range(FRAC_PI_2 + short, 3.0 * FRAC_PI_2 - short);
    let a = upright(0.0, 0.0, 2.0, turn, (-5.0, 5.0));
    let b = leaning([0.0; 3], FRAC_PI_2, [1.0, 0.0], 2.0, 5.0);
    for (first, second) in both_ways(&a, &b) {
        let result = checked(first, second);
        assert_eq!(result.curves().len(), 2, "{result:?}");
        assert_eq!(result.points().len(), 2, "{result:?}");
        for found in result.points() {
            assert_eq!(found.kind, PointKind::Crossing);
            assert_eq!(found.on_curves.len(), 2, "{result:?}");
            for on in &found.on_curves {
                let curve = &result.curves()[on.curve].curve;
                let gap = (curve.evaluate(on.parameter).unwrap() - found.point).length();
                assert!(gap > 0.5 * t && gap < t, "{gap}: {result:?}");
            }
        }
    }
}

#[test]
fn a_long_ellipse_is_allowed_the_rounding_of_its_flat_angle_at_a_rim() {
    // At 0.01 rad between the axes the long ellipse climbs to `r / tan(a / 2)`,
    // and is rounded 200 times as far as the shapes. A rim that much above its
    // top is still touched.
    let angle: f64 = 0.01;
    let top = 2.0 / (angle / 2.0).tan();
    let a = upright(0.0, 0.0, 2.0, FULL, (top + 1e-9, 500.0));
    let b = leaning([0.0; 3], angle, [1.0, 0.0], 2.0, 600.0);
    for (first, second) in both_ways(&a, &b) {
        let result = checked(first, second);
        assert!(result.curves().is_empty(), "{result:?}");
        let [found] = result.points() else {
            panic!("{result:?}")
        };
        assert!((found.point.z - top).abs() < 1e-9, "{result:?}");
    }
}

#[test]
fn a_turn_is_met_by_the_angle_about_its_axis_to_second_order() {
    // Cylinders four tolerances in radius whose axes miss by most of one: the
    // ellipses' own angle is off that about an axis by a tenth of a radian,
    // and the second order of that is more than this turn is long.
    let radius = 4.0 * BINARY;
    let turn = range(FRAC_PI_4 - 2.5e-3, FRAC_PI_4 + 2.5e-3);
    let a = upright(0.0, 0.0, radius, turn, (-1.0, 1.0));
    let (sin, cos) = FRAC_PI_3.sin_cos();
    let f = frame([0.0, 0.9 * BINARY, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    let b = cylinder(f, radius, FULL, (-1.0, 1.0));
    for (first, second) in both_ways(&a, &b) {
        let result = solve(first, second, binary_tol());
        assert_eq!(result.points().len(), 2, "{result:?}");
        for found in result.points() {
            let angle = found.point.y.atan2(found.point.x);
            assert!((angle - FRAC_PI_4).abs() < 2.5e-3 + 1e-12, "{angle}");
        }
    }
}

#[test]
fn axes_more_than_45_degrees_apart_are_never_parallel() {
    // Cylinders so small that any lean moves them by less than the tolerance.
    let radius = 0.2 * BINARY;
    let height = (0.0, 0.5 * BINARY);
    let a = upright(0.0, 0.0, radius, FULL, height);
    for (degrees, parallel) in [(44.0_f64, true), (46.0, false)] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let f = frame([10.0 * BINARY, 0.0, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
        let b = cylinder(f, radius, FULL, height);
        for (first, second) in both_ways(&a, &b) {
            match intersect_surfaces(first, second, binary_tol()) {
                Ok(found) if parallel => assert!(found.is_empty(), "{found:?}"),
                Err(IntersectError::UnsupportedSurface) if !parallel => {}
                other => panic!("{degrees}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_rim_that_an_ellipse_passes_by_rounding_alone_has_its_p_curves() {
    // The radius is 2 and the axes are 0.7 rad apart, so that the ellipses
    // reach `2 / tan(0.35)` and `2 tan(0.35)` up the upright one. A rim that is
    // that little below either is more than the fit takes for the rim itself.
    let b = leaning([0.0; 3], 0.7, [1.0, 0.0], 2.0, 30.0);
    let slope = 0.35_f64.tan();
    for top in [2.0 / slope, 2.0 * slope] {
        for past in (-15..=-11).flat_map(|e| [1.0, 3.0].map(|k| k * 10.0_f64.powi(e))) {
            // The lower rim, 2 m down, widens what counts as rounding.
            let a = upright(0.0, 0.0, 2.0, FULL, (-2000.0, top - past));
            for (first, second) in both_ways(&a, &b) {
                let result = intersect_surfaces(first, second, tol());
                let result = result.unwrap_or_else(|error| panic!("{top} {past:e}: {error}"));
                assert_eq!(result.curves().len(), 2, "{top} {past:e}: {result:?}");
                check_intersection(first, second, &result, tol(), &CheckOptions::default());
            }
        }
    }
}

#[test]
fn lines_far_from_the_origin_are_placed_from_the_difference_of_the_origins() {
    // Both origins are exact 8 m out, `2^-17` apart, and the second axis parts
    // from the first as well: a point built up out there would round off the
    // digits of where the lines of this shallow cut are.
    let apart = 2.0_f64.powi(-17);
    let height = 100.0;
    let (sin, cos) = (0.9 * tol().linear() / height).sin_cos();
    let a = upright(8192.0, 8192.0, 50.0, FULL, (0.0, height));
    let origin = [8192.0 + apart, 8192.0, 0.0];
    let f = frame(origin, [0.0, sin, cos], [1.0, 0.0, 0.0]);
    let b = cylinder(f, 50.0, FULL, (0.0, height));
    // The offset halfway up, and the lines square to it through its middle.
    let part = sin * height / 2.0;
    let size = apart.hypot(part);
    let half = (50.0 * 50.0 - size * size / 4.0).sqrt();
    let expected: Vec<[f64; 2]> = [half, -half]
        .iter()
        .map(|aside| {
            let x = apart / 2.0 - aside * part / size;
            let y = part / 2.0 + aside * apart / size;
            [8192.0 + x, 8192.0 + y]
        })
        .collect();
    let result = solve(&a, &b, tol());
    are_lines(&result, &[Contact::Transversal; 2]);
    // The rims of the second lean, so that the heights of the ends are not
    // compared.
    let ends = all_ends(&result).concat();
    for [x, y] in expected {
        let found = ends.iter().filter(|p| (p.x - x).hypot(p.y - y) < 1e-7);
        assert_eq!(found.count(), 2, "{x} {y}: {ends:?}");
    }
}
