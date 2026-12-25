//! Two cylinders at the limits of the rules: which way a coincident pair
//! faces, lines of pairs that are almost one surface, and coincidence judged
//! against dense samples of the patches.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, range, tol};
use crate::surface_common::{Rng, checked, ends, solve};
use crate::surface_cylinder_sweeps::moved;
use crate::surface_cylinders::{FULL, both_ways, upright};
use geometry::{Cylinder, ParameterRange, Surface};
use intersect::{Facing, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, TAU};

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
    // Radius, the difference of the radii, the distance of the axes and the
    // angle between them.
    for (radius, difference, apart, lean) in
        [(9000.0, 6e-6, 1.2e-5, 0.0), (700.0, 9e-6, 1e-8, 5e-8)]
    {
        let a = upright(0.0, 0.0, radius, FULL, (-42.0, 42.0));
        let (sin, cos) = f64::sin_cos(lean);
        let f = frame([apart, 0.0, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
        let b = cylinder(f, radius + difference, FULL, (-100.0, 100.0));
        for case in 0..50 {
            let motion = rng.motion();
            let (a, b) = (moved(&a, &motion), moved(&b, &motion));
            let f = a.frame();
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, tol());
                let [curve] = result.curves() else {
                    panic!("{radius} {case}: {result:?}")
                };
                let mut heights = ends(curve).map(|p| (p - f.origin()).dot(f.z_axis()));
                heights.sort_by(f64::total_cmp);
                assert!(
                    (heights[0] + 42.0).abs() < 1e-8 && (heights[1] - 42.0).abs() < 1e-8,
                    "{radius} {case}: {heights:?}"
                );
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
