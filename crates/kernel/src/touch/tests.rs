use super::*;
use crate::boolean::run::run;
use crate::locate_solid::tests::bodies::stored;
use crate::{BooleanOptions, Operation};
use geometry::{Cylinder, Frame, ParameterRange, Plane, Vector3};
use intersect::{Contact, intersect_surfaces};
use std::f64::consts::PI;
use test_bodies::{block, cylinder};
use topology::IdSource;

const T: f64 = 1.0 / 1024.0;
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn frame(at: [f64; 3], axis: [f64; 3]) -> Frame {
    let [x, y, z] = at;
    let [a, b, c] = axis;
    let hint = if a.abs() < 0.5 {
        Vector3::new(1.0, 0.0, 0.0)
    } else {
        Vector3::new(0.0, 1.0, 0.0)
    };
    Frame::new(
        Point3::new(x, y, z),
        Vector3::new(a, b, c),
        hint,
        tolerance(),
    )
    .unwrap()
}

/// A flat face through `at` with `normal` out of its solid.
fn plane(at: [f64; 3], normal: [f64; 3]) -> Plane {
    let wide = ParameterRange::new(-200.0, 200.0).unwrap();
    Plane::new(frame(at, normal), wide, wide, tolerance()).unwrap()
}

/// The wall of a drum on `at`, going `height` along `axis`.
fn wall(at: [f64; 3], axis: [f64; 3], radius: f64, height: f64) -> Cylinder {
    let heights = ParameterRange::new(0.0, height).unwrap();
    Cylinder::new(
        frame(at, axis),
        radius,
        ParameterRange::FULL_TURN,
        heights,
        // Fine enough for radii of tens of nanometres.
        Tolerance::new(1e-8, 1e-11).unwrap(),
    )
    .unwrap()
}

/// The answer for two solids, which has to be the same in the other order.
fn judged(one: Side, other: Side) -> Option<Touch> {
    let found = touch([one, other], tolerance());
    let swapped = touch([other, one], tolerance());
    let turned = swapped.map(|t| Touch {
        outside: [t.outside[1], t.outside[0]],
        ..t
    });
    assert_eq!(found, turned);
    found
}

/// A drum of radius 2 along x beside the top of a slab, on the side `up`, with
/// its axis `q` from it.
fn on_a_slab(q: f64, up: f64) -> Option<Touch> {
    let slab = plane([0.0; 3], [0.0, 0.0, up]);
    let drum = wall([0.0, 0.0, up * q], X, 2.0, 8.0);
    judged((&slab, true), (&drum, true))
}

/// Two drums along z with these radii and senses, their axes `apart` along x.
fn drums(apart: f64, radii: [f64; 2], senses: [bool; 2]) -> Option<Touch> {
    let one = wall([0.0; 3], Z, radii[0], 8.0);
    let other = wall([apart, 0.0, 0.0], Z, radii[1], 8.0);
    judged((&one, senses[0]), (&other, senses[1]))
}

/// Whether there is a touch a number below, at and above the one number `edge`
/// where it ends, with `inwards` the way to the touches.
fn around(edge: f64, inwards: bool, found: impl Fn(f64) -> bool) {
    let (inside, past) = if inwards {
        (edge.next_up(), edge.next_down())
    } else {
        (edge.next_down(), edge.next_up())
    };
    assert!(found(inside), "{inside:e} just inside {edge:e}");
    assert!(!found(edge), "{edge:e} itself");
    assert!(!found(past), "{past:e} just past {edge:e}");
}

#[test]
fn a_plane_and_a_cylinder_touch_under_the_tolerance_from_either_side() {
    for up in [1.0, -1.0] {
        around(2.0 + T, false, |q| on_a_slab(q, up).is_some());
        around(2.0 - T, true, |q| on_a_slab(q, up).is_some());
        assert!(on_a_slab(2.0, up).is_some());
    }
}

#[test]
fn walls_outside_each_other_touch_under_the_tolerance() {
    let found = |apart| drums(apart, [2.0, 1.5], [true; 2]).is_some();
    around(3.5 + T, false, found);
    around(3.5 - T, true, found);
    assert!(found(3.5));
}

#[test]
fn nested_walls_touch_under_the_tolerance() {
    let found = |apart| drums(apart, [3.0, 1.5], [true; 2]).is_some();
    around(1.5 - T, true, found);
    around(1.5 + T, false, found);
    assert!(found(1.5));
}

#[test]
fn nested_walls_need_radii_the_tolerance_apart() {
    let found = |thin| drums(T / 2.0, [2.0, thin], [true; 2]).is_some();
    let edge: f64 = 2.0 - T;
    assert!(found(edge), "radii that differ by the tolerance");
    assert!(found(edge.next_down()), "by just over it");
    assert!(!found(edge.next_up()), "by just under it");
}

#[test]
fn walls_of_one_radius_touch_from_outside_only() {
    for gap in [0.0, T / 2.0, -T / 2.0] {
        assert!(drums(4.0 + gap, [2.0, 2.0], [true; 2]).is_some());
    }
    assert!(drums(4.0 + 2.0 * T, [2.0, 2.0], [true; 2]).is_none());
    assert!(drums(T / 2.0, [2.0, 2.0], [true; 2]).is_none());
}

/// A drum of radius 2, 8 long, on a slab, whose axis is `from` over it at one
/// end and `to` at the other, past the radius.
fn leaning_on_a_slab(from: f64, to: f64) -> Option<Touch> {
    let slab = plane([0.0; 3], Z);
    let drum = wall([0.0, 0.0, 2.0 + from], [8.0, 0.0, to - from], 2.0, 8.0);
    judged((&slab, true), (&drum, true))
}

/// The same against a drum of radius 1.5 along z, leaning away from it.
fn leaning_beside_a_drum(from: f64, to: f64) -> Option<Touch> {
    let one = wall([0.0; 3], Z, 2.0, 8.0);
    let other = wall([3.5 + from, 0.0, 0.0], [to - from, 0.0, 8.0], 1.5, 8.0);
    judged((&one, true), (&other, true))
}

#[test]
fn a_lean_is_a_touch_if_the_gap_is_under_the_tolerance_at_both_ends() {
    for leaning in [leaning_on_a_slab, leaning_beside_a_drum] {
        assert!(leaning(0.0, 0.9 * T).is_some());
        assert!(leaning(0.9 * T, 0.0).is_some());
        assert!(leaning(0.5 * T, 1.45 * T).is_none());
        assert!(leaning(1.45 * T, 0.5 * T).is_none());
        assert!(leaning(0.5 * T, 1.5 * T).is_none());
        assert!(leaning(-1.45 * T, -0.5 * T).is_none());
    }
}

#[test]
fn a_long_drum_that_leans_over_its_length_touches_nothing() {
    let slab = plane([0.0; 3], Z);
    let drum = wall([0.0, 0.0, 2.0 - T], [100.0, 0.0, 2.0 * T], 2.0, 100.0);
    assert_eq!(judged((&slab, true), (&drum, true)), None);
}

// Both ends are within the tolerance, but the lean over the height is not.
#[test]
fn a_lean_of_the_tolerance_or_more_over_the_height_has_no_line() {
    assert!(leaning_on_a_slab(-0.9 * T, 0.9 * T).is_none());
    assert!(leaning_beside_a_drum(-0.9 * T, 0.9 * T).is_none());
}

#[test]
fn nested_walls_that_cut_deeper_between_their_ends_are_no_touch() {
    let outer = wall([0.0; 3], Z, 2.0 + 1.2 * T, 8.0);
    let swaying = wall([0.15 * T, -0.3 * T, 0.0], [0.0, 0.9 * T, 8.0], 2.0, 8.0);
    assert_eq!(judged((&outer, true), (&swaying, true)), None);
    let straight = wall([0.15 * T, 0.15 * T, 0.0], Z, 2.0, 8.0);
    assert!(judged((&outer, true), (&straight, true)).is_some());
}

// Along the direction halfway up, both ends are within the tolerance of a
// touch; to the side of it one wall is the tolerance and more into the other.
#[test]
fn nested_walls_that_cut_deeper_to_one_side_are_no_touch() {
    let outer = wall([0.0; 3], Z, 2.0 + T, 8.0);
    let found = |side: f64| {
        let inner = wall([1.95 * T, -side, 0.0], [0.0, 2.0 * side, 8.0], 2.0, 8.0);
        judged((&outer, true), (&inner, true))
    };
    assert!(found(0.0).is_some());
    assert!(found(0.49 * T).is_none());
}

// The axes are within the difference of the radii at the low end, and the
// tolerance and more past it at the high one only.
#[test]
fn nested_walls_that_cut_deeper_at_their_high_end_only_are_no_touch() {
    let outer = wall([0.0; 3], Z, 2.0 + T, 8.0);
    let found = |side: f64| {
        let inner = wall([1.9 * T, 0.0, 0.0], [0.0, side, 8.0], 2.0, 8.0);
        judged((&outer, true), (&inner, true))
    };
    assert!(found(0.5 * T).is_some());
    assert!(found(0.7 * T).is_none());
}

#[test]
fn walls_that_share_one_height_touch() {
    let found = |start| {
        let one = wall([0.0; 3], Z, 2.0, 5.0);
        let other = wall([4.0, 0.0, start], Z, 2.0, 5.0);
        judged((&one, true), (&other, true))
    };
    let touch = found(5.0).unwrap();
    assert_eq!(touch.line, [Point3::new(2.0, 0.0, 5.0); 2]);
    assert!(found((5.0 + T).next_down()).is_some());
    assert_eq!(found(5.0 + T), None);
    assert_eq!(found((5.0 + T).next_up()), None);
}

#[test]
fn an_axis_may_run_either_way() {
    let one = wall([0.0; 3], Z, 2.0, 8.0);
    for axis in [1.0, -1.0] {
        let other = wall([3.5, 0.0, 4.0 - 4.0 * axis], [0.0, 0.0, axis], 1.5, 8.0);
        let line = judged((&one, true), (&other, true)).unwrap().line;
        assert_eq!(line, [0.0, 8.0].map(|z| Point3::new(2.0, 0.0, z)));
    }
}

#[test]
fn surfaces_that_cross_or_stand_on_one_another_have_no_line() {
    let slab = plane([0.0; 3], Z);
    let standing = wall([0.0; 3], Z, 2.0, 8.0);
    assert_eq!(judged((&slab, false), (&standing, true)), None);
    let across = wall([-4.0, 3.5, 0.0], X, 1.5, 8.0);
    assert_eq!(judged((&standing, true), (&across, true)), None);
    let side = plane([2.0, 0.0, 0.0], X);
    assert_eq!(judged((&slab, true), (&side, true)), None);
}

#[test]
fn the_line_is_halfway_between_the_two() {
    let near = |touch: Option<Touch>, want: [[f64; 3]; 2]| {
        let line = touch.unwrap().line;
        for (end, [x, y, z]) in line.into_iter().zip(want) {
            let off = (end - Point3::new(x, y, z)).length();
            assert!(off < 1e-12, "{end:?} is {off:e} off");
        }
    };
    near(
        on_a_slab(2.0 + T / 2.0, 1.0),
        [[0.0, 0.0, T / 4.0], [8.0, 0.0, T / 4.0]],
    );
    let outside = drums(3.5 + T / 2.0, [2.0, 1.5], [true; 2]);
    near(
        outside,
        [[2.0 + T / 4.0, 0.0, 0.0], [2.0 + T / 4.0, 0.0, 8.0]],
    );
    let nested = drums(1.5 - T / 2.0, [3.0, 1.5], [true; 2]);
    near(
        nested,
        [[3.0 - T / 4.0, 0.0, 0.0], [3.0 - T / 4.0, 0.0, 8.0]],
    );
}

#[test]
fn the_bends_say_which_face_is_outside_the_other() {
    let drum = wall([0.0, 0.0, 2.0], X, 2.0, 8.0);
    let outside = |normal, sense| {
        let flat = plane([0.0; 3], normal);
        judged((&flat, true), (&drum, sense)).unwrap().outside
    };
    // A drum on a plate, in a box, and the same with a round hole for the drum.
    assert_eq!(outside(Z, true), [true, true]);
    assert_eq!(outside([0.0, 0.0, -1.0], true), [true, false]);
    assert_eq!(outside(Z, false), [false, true]);
    assert_eq!(outside([0.0, 0.0, -1.0], false), [false, false]);
    // A pin in a wider hole, a drum in a drum, side by side.
    let nested = |senses| drums(1.5, [3.0, 1.5], senses).unwrap().outside;
    assert_eq!(nested([false, true]), [true, true]);
    assert_eq!(nested([true, true]), [true, false]);
    assert_eq!(nested([true, false]), [false, false]);
    let beside = drums(3.5, [2.0, 1.5], [true; 2]).unwrap();
    assert_eq!(beside.outside, [true, true]);
}

/// Checks that the point of the thinner wall `band` from the line is within the
/// tolerance of the other surface, and that the one just past it is not.
/// `distance` is that of the point at an angle from the line.
fn ends_the_band(band: f64, radius: f64, tolerance: f64, distance: impl Fn(f64) -> f64) {
    let [within, past] = [0.999, 1.001].map(|part| distance(part * band / radius));
    assert!(within < tolerance, "{within:e} at {band}");
    assert!(past > tolerance, "{past:e} at {band}");
}

#[test]
fn the_band_ends_where_the_two_are_the_tolerance_apart() {
    let fine = Tolerance::new(1e-5, 1e-11).unwrap();
    for (r, in_tolerances) in [(0.05, 100.0), (2.0, 632.0), (2000.0, 20000.0)] {
        for gap in [0.0, 0.5e-5] {
            let slab = plane([0.0; 3], Z);
            let drum = wall([0.0, 0.0, r + gap], X, r, 8.0);
            let band = touch([(&slab, true), (&drum, true)], fine).unwrap().band;
            let rise = |angle: f64| gap + 2.0 * r * (angle / 2.0).sin().powi(2);
            ends_the_band(band, r, 1e-5, rise);
            if gap == 0.0 {
                let listed = in_tolerances * 1e-5;
                assert!((band - listed).abs() < 0.01 * listed, "{band} for {r}");
            }
        }
    }
}

#[test]
fn the_band_of_two_walls_is_measured_round_the_thinner() {
    let fine = Tolerance::new(1e-5, 1e-11).unwrap();
    let cases = [
        (2.0, 1.5, 3.5),
        (2000.0, 1000.0, 3000.0),
        (3.0, 1.5, 1.5),
        (2000.0, 1000.0, 1000.0),
        // Radii 1.2 tolerances apart: most of the way round.
        (2.0 + 1.2e-5, 2.0, 1.2e-5),
        // Radii of a few tolerances, where the tolerance counts beside them.
        (3e-5, 2e-5, 5e-5),
        (5e-5, 2e-5, 3e-5),
    ];
    for (r, s, apart) in cases {
        let one = wall([0.0; 3], Z, r, 8.0);
        let other = wall([apart, 0.0, 0.0], Z, s, 8.0);
        let band = touch([(&one, true), (&other, true)], fine).unwrap().band;
        let outside = apart > r;
        ends_the_band(band, s, 1e-5, |angle: f64| {
            // The angle from the point of the thinner wall that faces the line.
            let turn = if outside { PI - angle } else { angle };
            let from = (apart + s * turn.cos()).hypot(s * turn.sin());
            (from - r).abs()
        });
    }
}

#[test]
fn a_leaning_touch_has_the_band_of_its_nearer_end() {
    let widest = leaning_on_a_slab(0.0, 0.9 * T).unwrap().band;
    let level = on_a_slab(2.0, 1.0).unwrap().band;
    assert!((widest - level).abs() < 1e-9, "{widest} beside {level}");
    let widest = leaning_beside_a_drum(0.0, 0.9 * T).unwrap().band;
    let level = drums(3.5, [2.0, 1.5], [true; 2]).unwrap().band;
    assert!((widest - level).abs() < 1e-9, "{widest} beside {level}");
}

// A drum that lies on a cube, its edges storing three times the tolerance.
#[test]
fn only_the_tolerance_of_the_call_makes_a_touch() {
    let cube = block([8.0; 3], &frame([0.0; 3], Z), tolerance())
        .unwrap()
        .body;
    for (gap, touches) in [(0.5 * T, true), (1.5 * T, false)] {
        let lying = frame([0.0, 4.0, 10.0 + gap], X);
        let drum = cylinder(2.0, 8.0, &lying, tolerance()).unwrap().body;
        let drum = stored(&drum, 3.0 * T);
        let found = cube.faces().iter().any(|(face, _)| {
            let walls = drum.faces().iter().map(|(wall, _)| wall);
            beside(&drum, walls, &cube, face, tolerance()).is_some()
        });
        assert_eq!(found, touches, "a gap of {gap}");
    }
}

#[test]
fn a_reversed_plane_bends_as_one_that_faces_the_other_way() {
    let drum = wall([0.0, 0.0, 2.0], X, 2.0, 8.0);
    for (normal, reversed) in [(Z, [true, false]), ([0.0, 0.0, -1.0], [true, true])] {
        let flat = plane([0.0; 3], normal);
        let touch = judged((&flat, false), (&drum, true)).unwrap();
        assert_eq!(touch.outside, reversed, "{normal:?}");
    }
}

/// Whether `intersect_surfaces` answers with a touching line, as it does for a
/// touch of surfaces that it takes as lying along each other.
fn meets_in_a_line(one: &dyn Surface, other: &dyn Surface) -> bool {
    intersect_surfaces(one, other, tolerance()).is_ok_and(|met| {
        let lines = met.curves();
        !lines.is_empty() && lines.iter().all(|line| line.contact == Contact::Tangent)
    })
}

/// Checks that the two rules take the pairs that `at` makes, by the sine of
/// their lean, as parallel up to the sine `edge` and no further.
fn agrees_about(edge: f64, at: impl Fn(f64) -> (Box<dyn Surface>, Cylinder)) {
    for part in [0.999, 1.0 - 1e-9, 1.0, 1.0 + 1e-9, 1.001] {
        let (one, other) = at(part * edge);
        let found = judged((one.as_ref(), true), (&other, true)).is_some();
        let met = meets_in_a_line(one.as_ref(), &other);
        assert_eq!(found, met, "{part} of {edge:e}");
        if part != 1.0 {
            assert_eq!(found, part < 1.0, "{part} of {edge:e}");
        }
    }
}

#[test]
fn a_wall_lies_along_a_plane_where_intersect_surfaces_says_so() {
    // Wider and as short, the two measure the gap differently: `q - r` here,
    // and `q / cos - r` there.
    for (r, h) in [(2.0, 8.0), (256.0, 1.0)] {
        agrees_about(T / h, |sine: f64| {
            let cosine = (1.0 - sine * sine).sqrt();
            let low = r + T / 4.0 - sine * h / 2.0;
            let drum = wall([0.0, 0.0, low], [cosine, 0.0, sine], r, h);
            (Box::new(plane([0.0; 3], Z)), drum)
        });
    }
}

#[test]
fn walls_are_parallel_where_intersect_surfaces_says_so() {
    // Radius and height of the wider, then of the thinner.
    let pairs = [
        (2.0, 8.0, 1.5, 8.0),
        (2.0, 1000.0, 1.5, 8.0),
        (2.0, 8.0, 1.5, 1000.0),
        // The radius counts for more than the height.
        (2048.0, 1.0, 1.5, 1.0),
        (2048.0, 8.0, 1024.0, 8.0),
    ];
    for (r, long, s, other) in pairs {
        let (h, d) = (f64::min(long, other), 2.0 * r);
        // The sine at which `sine * (h + sine * d)` is the tolerance.
        let edge = 2.0 * T / (h + (h * h + 4.0 * d * T).sqrt());
        agrees_about(edge, |sine: f64| {
            let cosine = (1.0 - sine * sine).sqrt();
            let from = r + s + T / 4.0 - sine / cosine * h / 2.0;
            let thin = wall([from, 0.0, 0.0], [sine, 0.0, cosine], s, other);
            (Box::new(wall([0.0; 3], Z, r, long)), thin)
        });
    }
}

// Shorter than the tolerance, so that `s (h + s d)` is under it at any angle:
// only the 45 degrees keep the two from counting as parallel.
#[test]
fn surfaces_more_than_45_degrees_apart_do_not_lie_along_each_other() {
    // The angle is that of the drum's axis from the plane.
    let slab = |degrees: f64| {
        let (sine, cosine) = degrees.to_radians().sin_cos();
        let normal = [0.0, cosine, sine];
        let flat = plane(normal.map(|part| -2.0 * part), normal);
        let drum = wall([0.0; 3], Z, 2.0, T / 4.0);
        judged((&flat, true), (&drum, true))
    };
    assert!(slab(44.0).is_some());
    assert_eq!(slab(46.0), None);
    let radius = T / 4.0;
    let one = wall([0.0; 3], Z, radius, T / 4.0);
    let turned = |degrees: f64| {
        let (sine, cosine) = degrees.to_radians().sin_cos();
        let from = [2.0 * radius, 0.0, 0.0];
        wall(from, [0.0, sine, cosine], radius, T / 4.0)
    };
    assert!(judged((&one, true), (&turned(44.0), true)).is_some());
    assert_eq!(judged((&one, true), (&turned(46.0), true)), None);
}

// The offset of the axes turns up the shared heights.
#[test]
fn the_line_is_where_the_axes_are_halfway_up() {
    let side = 0.45 * T;
    let one = wall([0.0; 3], Z, 2.0, 8.0);
    let swaying = wall([3.5, -side, 0.0], [0.0, 2.0 * side, 8.0], 1.5, 8.0);
    let line = judged((&one, true), (&swaying, true)).unwrap().line;
    for (end, z) in line.into_iter().zip([0.0, 8.0]) {
        let off = (end - Point3::new(2.0, 0.0, z)).length();
        assert!(off < 1e-6, "{end:?} is {off:e} off");
    }
}

#[test]
fn a_face_beside_the_edge_that_does_not_touch_is_passed_over() {
    let cube = block([8.0; 3], &frame([0.0; 3], Z), tolerance())
        .unwrap()
        .body;
    let lying = frame([0.0, 4.0, 10.0], X);
    let drum = cylinder(2.0, 8.0, &lying, tolerance()).unwrap().body;
    let mut beside_the_rim: Vec<_> = drum.faces().iter().map(|(face, _)| face).collect();
    let is_wall = |&face: &Handle<Face>| {
        let (surface, _) = side(&drum, face).unwrap();
        surface.as_any().is::<Cylinder>()
    };
    beside_the_rim.sort_by_key(is_wall);
    assert!(!is_wall(&beside_the_rim[0]));
    let found = cube.faces().iter().any(|(face, _)| {
        let faces = beside_the_rim.iter().copied();
        beside(&drum, faces, &cube, face, tolerance()).is_some()
    });
    assert!(found);
}

/// What [`beside`] says of the wall of `other` and the faces of `body`.
fn outside_beside(body: &Body, other: &Body) -> Vec<[bool; 2]> {
    let walls = other.faces().iter().map(|(face, _)| face);
    walls
        .filter_map(|face| {
            let faces = body.faces().iter().map(|(face, _)| face);
            beside(body, faces, other, face, tolerance()).map(|touch| touch.outside)
        })
        .collect()
}

// The sense of the face of each body is the one that `beside` passes on.
#[test]
fn the_senses_of_both_bodies_say_which_face_is_outside_beside_an_edge() {
    let ids = IdSource::new();
    let drum = |at, radius, height| {
        let body = cylinder(radius, height, &frame(at, Z), tolerance()).unwrap();
        let mut copy = Body::new(ids.clone());
        copy.copy_from_with_new_ids(&body.body).unwrap();
        copy
    };
    let cube = block([8.0; 3], &frame([0.0; 3], Z), tolerance())
        .unwrap()
        .body;
    let mut slab = Body::new(ids.clone());
    slab.copy_from_with_new_ids(&cube).unwrap();
    // A drum against a side of a cube.
    let against = drum([10.0, 4.0, 2.0], 2.0, 4.0);
    assert_eq!(outside_beside(&slab, &against), [[true, true]]);
    // A pin that touches the wall of a hole from inside it.
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let hole = drum([4.0, 4.0, -1.0], 3.0, 10.0);
    let plate = run(Operation::Subtraction, slab, hole, options).unwrap();
    let pin = drum([5.5, 4.0, -1.0], 1.5, 10.0);
    assert_eq!(outside_beside(plate.body(), &pin), [[true, true]]);
    assert_eq!(outside_beside(&pin, plate.body()), [[true, true]]);
}

// A radius of 2000 and a sine `s` of the lean: the product `2000 s^2` is a 64th
// of the tolerance where `s` is `edge`.
#[test]
fn a_wall_that_leans_too_far_for_its_radius_is_told_apart() {
    let edge = (T / 64.0 / 2000.0).sqrt();
    let flat = plane([0.0; 3], Z);
    let other = wall([3500.0, 0.0, 0.0], Z, 1500.0, 0.1);
    for (part, too_far) in [(0.999, false), (1.001, true)] {
        let sine = part * edge;
        let cosine = (1.0 - sine * sine).sqrt();
        let lying = wall([0.0, 0.0, 2000.0], [cosine, 0.0, sine], 2000.0, 0.1);
        let upright = wall([0.0; 3], [sine, 0.0, cosine], 2000.0, 0.1);
        for pair in [[&flat as &dyn Surface, &lying], [&other, &upright]] {
            let [one, two] = pair.map(|surface| (surface, true));
            assert_eq!(leans_too_far([one, two], tolerance()), too_far, "{part}");
            assert_eq!(leans_too_far([two, one], tolerance()), too_far, "{part}");
        }
    }
}

// Where the radius times the square of the sine is a 64th of the tolerance
// exactly, the lean is too far, whatever the last bits of the sine are.
#[test]
fn a_lean_of_exactly_a_64th_of_the_tolerance_is_too_far() {
    let flat = plane([0.0; 3], Z);
    let sine: f64 = 1.0 / 2048.0;
    let cosine = (1.0 - sine * sine).sqrt();
    let lying = wall([0.0, 0.0, 2000.0], [cosine, 0.0, sine], 2000.0, 0.1);
    let axis = lying.frame().z_axis().dot(flat.frame().z_axis());
    let exact = 64.0 * (2000.0 * axis * axis);
    for (linear, too_far) in [
        (exact.next_down(), true),
        (exact, true),
        (exact.next_up(), false),
    ] {
        let tolerance = Tolerance::new(linear, 1e-11).unwrap();
        let faces = [&flat as &dyn Surface, &lying].map(|surface| (surface, true));
        assert_eq!(leans_too_far(faces, tolerance), too_far, "{linear}");
    }
}
