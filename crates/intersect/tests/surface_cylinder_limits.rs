//! Two cylinders at the limits of the rules: which way a coincident pair
//! faces, lines of pairs that are almost one surface, and coincidence judged
//! against dense samples of the patches.

use crate::fixtures::{cylinder, frame, range, tol};
use crate::surface_common::{Rng, checked, solve};
use crate::surface_cylinders::{FULL, upright};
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
