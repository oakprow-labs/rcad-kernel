//! Two cylinders at the limits of the rules: which way a coincident pair
//! faces, lines of pairs that are almost one surface, and coincidence judged
//! against dense samples of the patches.

use crate::fixtures::{cylinder, frame, range, tol};
use crate::surface_common::{Rng, checked, ends, solve};
use crate::surface_cylinder_sweeps::moved;
use crate::surface_cylinders::{FULL, both_ways, upright};
use intersect::{Facing, SurfaceIntersection};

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
