//! S9 on rational faces with uneven weights. Such a face can run most of its
//! way beside the ends of its parameters, between the first points of a rule
//! and the end, so that two counts of points agree on a volume that is wrong.
//! Through the public API only. Written before the code.

use crate::collapsed_bodies::{clamped, tol};
use crate::right_way_out::{Shape, between, patch, signed_volume};
use geometry::Point3;
use nurbs::NurbsSurface;
use std::sync::Arc;
use topology::{Body, GeometricError, Measure, MeasureError, MeasureOptions};

/// Up to `DECIDED`, each solid here has to be decided. Above it, it may not be.
const WEIGHTS: [f64; 3] = [300.0, 1e3, 1e6];
const DECIDED: f64 = 1e3;

/// A Bézier patch with the control points and weights that `at` gives for
/// their places in the net.
fn weighted(degree: usize, at: impl Fn([usize; 2]) -> ([f64; 3], f64)) -> Shape {
    let net = (0..=degree).flat_map(|i| (0..=degree).map(move |j| [i, j]));
    let (points, weights): (Vec<_>, Vec<_>) = net.map(at).unzip();
    let points = points.into_iter().map(|[x, y, z]| Point3::new(x, y, z));
    let knots = clamped(degree, &[]);
    Arc::new(NurbsSurface::new(knots.clone(), knots, points.collect(), weights).unwrap())
}

/// A bicubic over the unit square, flat along its sides, whose four inner
/// points have this weight and are where `inner` puts them. Each of its
/// arguments is 0 or 1.
fn bicubic(weight: f64, inner: impl Fn([usize; 2]) -> [f64; 3]) -> Shape {
    weighted(3, |place| {
        if place.iter().all(|i| (1..3).contains(i)) {
            (inner(place.map(|i| i - 1)), weight)
        } else {
            let [x, y] = place.map(|i| i as f64 / 3.0);
            ([x, y, 0.0], 1.0)
        }
    })
}

/// The volume, if it is known which way out the solid is. As
/// `validate_geometry` has it, which says the same as `signed_shell_volume`.
fn judged(body: &Body) -> Option<Measure> {
    let measured = signed_volume(body);
    match body.validate_geometry(tol()) {
        Ok(()) => assert!(measured.unwrap().value() > 0.0),
        Err(GeometricError::ShellInsideOut { volume, .. }) => {
            assert_eq!(measured, Ok(volume));
            assert!(volume.value() < 0.0);
        }
        Err(GeometricError::ShellUndecided { error, .. }) => {
            assert_eq!(measured, Err(error));
            assert!(matches!(error, MeasureError::ErrorNotReached(_)));
        }
        other => panic!("{other:?}"),
    }
    measured.ok()
}

/// That neither the solid nor its inverse is taken for the other, and that a
/// volume that is found is within its error.
fn assert_not_mistaken(mut body: Body, weight: f64) {
    let outward = judged(&body);
    if weight <= DECIDED {
        let options = MeasureOptions::default().with_error(1e-3);
        let (fine, found) = (body.volume(&options).unwrap(), outward.unwrap());
        let off = (found.value() - fine.value()).abs();
        assert!(off <= found.error() + fine.error(), "{weight} {found:?}");
    }
    body.invert().unwrap();
    let inward = judged(&body);
    assert_eq!(outward.is_some(), inward.is_some(), "{weight}");
    assert!(outward.is_none_or(|found| found.value() > 0.0), "{weight}");
    assert!(inward.is_none_or(|found| found.value() < 0.0), "{weight}");
}

// All four inner points are over the middle, so the face is close to a pyramid.
#[test]
fn a_solid_under_a_strongly_weighted_peak_is_never_taken_for_its_inverse() {
    let peak = |weight, height| bicubic(weight, |_| [0.5, 0.5, height]);
    for weight in WEIGHTS {
        assert_not_mistaken(between(peak(1.0, 1.0), peak(weight, 2.0)), weight);
    }
}

// The inner points are over the corners of the square, so the face is close to
// a box. Points that miss its walls see only the top, whose area is the whole
// of the area across, as the walls cancel. The volume is a third of the box,
// which is less than there is under the other face.
#[test]
fn a_solid_whose_walls_are_missed_is_never_taken_for_its_inverse() {
    let box_like = |weight, height| bicubic(weight, |[i, j]| [i as f64, j as f64, height]);
    for weight in WEIGHTS {
        let under = bicubic(1.0, |[i, j]| {
            [(1 + i) as f64 / 3.0, (1 + j) as f64 / 3.0, 1.7]
        });
        assert_not_mistaken(between(under, box_like(weight, 1.0)), weight);
    }
}

/// `patch(degree, at)` with the weights `a^i b^j`. That is the same surface with
/// each parameter `t` at another speed, `a t / (1 - t + a t)` for `u`.
fn hurried(degree: usize, at: f64, [a, b]: [f64; 2]) -> Shape {
    weighted(degree, |place| {
        let inner = place.iter().all(|i| (1..degree).contains(i));
        let [x, y] = place.map(|i| i as f64 / degree as f64);
        let weight = a.powi(place[0] as i32) * b.powi(place[1] as i32);
        ([x, y, if inner { at } else { 0.0 }], weight)
    })
}

// The volume is known whatever the weights: it is the one between two patches of
// equal weights. With 1e5 and 1e-5 all the points on the upper face are beside
// one corner, and so are those on its edges. `between` puts the edges at an even
// speed, which is not the surface's, so this asks for the volume alone.
#[test]
fn the_error_covers_what_the_points_miss() {
    for height in [1.0, 1000.0] {
        let volume = height * 0.25;
        for (speed, decided) in [
            ([1.0, 1.0], true),
            ([1e2, 1.0], true),
            ([1e-2, 30.0], true),
            ([1.0, 1e-5], false),
            ([1e5, 1.0], false),
            ([1e5, 1e-5], false),
        ] {
            let body = between(patch(3, height), hurried(3, 2.0 * height, speed));
            let found = match signed_volume(&body) {
                Ok(found) if decided => found,
                Err(MeasureError::ErrorNotReached(best)) if !decided => best,
                other => panic!("{height} {speed:?} {other:?}"),
            };
            let off = (found.value() - volume).abs();
            assert!(off <= found.error(), "{height} {speed:?} {found:?}");
        }
    }
}
