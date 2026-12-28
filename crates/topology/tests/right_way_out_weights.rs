//! S9 on rational faces with uneven weights. Such a face can run most of its
//! way beside the ends of its parameters, between the first points of a rule
//! and the end, so that two counts of points agree on a volume that is wrong.
//! Through the public API only. Written before the code.

use crate::collapsed_bodies::{clamped, tol};
use crate::right_way_out::{
    Probe, Shape, between, between_on, bulge, patch, signed_volume, undecided,
};
use geometry::Point3;
use nurbs::NurbsSurface;
use rcad_topology::{Body, GeometricError, Measure, MeasureError, MeasureOptions};
use std::sync::Arc;

/// Up to `DECIDED`, each solid here has to be decided. Above it, it may not be.
const WEIGHTS: [f64; 3] = [300.0, 1e3, 1e6];
const DECIDED: f64 = 1e3;

/// Of the solids: as wide as high, a needle upright and one lying down, and a
/// plate. The weights cost the same points on each.
const SIZES: [[f64; 3]; 4] = [
    [1.0, 1.0, 1.0],
    [1e-3, 1e-3, 1e3],
    [1e5, 1e-2, 1e-2],
    [1e3, 1e3, 1e-3],
];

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
/// arguments is 0 or 1. Then stretched to `size`.
fn bicubic(size: [f64; 3], weight: f64, inner: impl Fn([usize; 2]) -> [f64; 3]) -> Shape {
    weighted(3, |place| {
        let ([x, y, z], weight) = if place.iter().all(|i| (1..3).contains(i)) {
            (inner(place.map(|i| i - 1)), weight)
        } else {
            let [x, y] = place.map(|i| i as f64 / 3.0);
            ([x, y, 0.0], 1.0)
        };
        ([x * size[0], y * size[1], z * size[2]], weight)
    })
}

/// The volume, if `validate_geometry` can tell which way out the solid is.
fn judged(body: &Body) -> Option<Measure> {
    match body.validate_geometry(tol()) {
        Ok(()) => {
            let measured = signed_volume(body).unwrap();
            assert!(measured.value() > 0.0);
            Some(measured)
        }
        Err(GeometricError::ShellInsideOut { volume, .. }) => {
            assert!(volume.value() < 0.0);
            Some(volume)
        }
        Err(GeometricError::ShellUndecided { error, .. }) => {
            assert!(matches!(error, MeasureError::ErrorNotReached(_)));
            None
        }
        other => panic!("{other:?}"),
    }
}

/// That neither the solid nor its inverse is taken for the other. And up to
/// `DECIDED` that the volume is found, and within its error of this one.
fn assert_not_mistaken(mut body: Body, weight: f64, volume: f64) {
    let outward = judged(&body);
    if weight <= DECIDED {
        let found = outward.unwrap();
        let off = (found.value() - volume).abs();
        assert!(off <= found.error(), "{weight} {volume} {found:?}");
    }
    body.invert().unwrap();
    let inward = judged(&body);
    assert_eq!(outward.is_some(), inward.is_some(), "{weight}");
    assert!(outward.is_none_or(|found| found.value() > 0.0), "{weight}");
    assert!(inward.is_none_or(|found| found.value() < 0.0), "{weight}");
}

/// The solid of each weight and size, whose volume goes with the size.
fn assert_none_mistaken(solid: impl Fn([f64; 3], f64) -> Body) {
    for weight in WEIGHTS {
        let volume = if weight <= DECIDED {
            let options = MeasureOptions::default().with_error(1e-4);
            solid(SIZES[0], weight).volume(&options).unwrap().value()
        } else {
            f64::NAN
        };
        for size in SIZES {
            let volume = volume * size.iter().product::<f64>();
            assert_not_mistaken(solid(size, weight), weight, volume);
        }
    }
}

// All four inner points are over the middle, so the face is close to a pyramid.
#[test]
fn a_solid_under_a_strongly_weighted_peak_is_never_taken_for_its_inverse() {
    assert_none_mistaken(|size, weight| {
        let peak = |weight, height| bicubic(size, weight, |_| [0.5, 0.5, height]);
        between_on([size[0], size[1]], peak(1.0, 1.0), peak(weight, 2.0))
    });
}

// The inner points are over the corners of the square, so the face is close to
// a box. Points that miss its walls see only the top, whose area is the whole
// of the area across, as the walls cancel. The volume is a third of the box,
// which is less than there is under the other face.
#[test]
fn a_solid_whose_walls_are_missed_is_never_taken_for_its_inverse() {
    assert_none_mistaken(|size, weight| {
        let over = bicubic(size, weight, |[i, j]| [i as f64, j as f64, 1.0]);
        let under = bicubic(size, 1.0, |[i, j]| {
            [(1 + i) as f64 / 3.0, (1 + j) as f64 / 3.0, 1.7]
        });
        between_on([size[0], size[1]], under, over)
    });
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

/// A wedge over the unit square that rises to the parabola `2 v (1 - v)` over
/// `x = 1 - wall`, and falls from there to nothing at `x = 1`.
fn wedge(wall: f64) -> Shape {
    let across = [0.0, 1.0 - wall, 1.0];
    let net = (0..9).map(|k| (k / 3, k % 3));
    let net = net.map(|(i, j)| Point3::new(across[i], j as f64 / 2.0, bulge(2)(i, j)));
    let (u, v) = (clamped(1, &[1.0 - wall]), clamped(2, &[]));
    Arc::new(NurbsSurface::new(u, v, net.collect(), vec![1.0; 9]).unwrap())
}

// The wall lies between the last point of every count and the end, and the
// surface does not tell of its breaks, so all counts agree on what is left. The
// wall has an area of a third and is at 1 from the vertex. What a flat part adds
// to the volume shows at least √6 times over in the moments.
#[test]
fn the_error_covers_a_wall_that_no_count_sees() {
    let (volume, wall) = (1.0 / 6.0, 1.0 / 9.0);
    let told = signed_volume(&between(patch(1, 0.0), wedge(1e-5))).unwrap();
    assert!((told.value() - volume).abs() <= told.error());

    let hidden = Probe::new(wedge(1e-5), 0.0..0.0);
    let best = undecided(&between(patch(1, 0.0), hidden), tol());
    assert!((best.value() - (volume - wall)).abs() < 1e-4, "{best:?}");
    assert!(best.error() >= 6.0_f64.sqrt() * wall, "{best:?}");
}
