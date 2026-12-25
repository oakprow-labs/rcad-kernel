//! The oracle that measures a body by Green's theorem: volume, area and the
//! solid angle seen from a point.

use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use std::f64::consts::{PI, TAU};
use std::time::Duration;
use test_bodies::measure::{
    OracleError, area, contains, face_integral, solid_angle, solid_angle_within, volume,
};
use test_bodies::{BlindHole, TestBody, block, block_with_blind_hole, cylinder, world};
use topology::MeasureOptions;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn placed(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let vector = |v: [f64; 3]| Vector3::new(v[0], v[1], v[2]);
    let [a, b, c] = origin;
    Frame::new(point(a, b, c), vector(z), vector(x), tolerance()).unwrap()
}

fn placements() -> [Frame; 3] {
    [
        world(),
        placed([1.0, 2.0, 3.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]),
        placed([-4.0, 0.1, 7.0], [1.0, -2.0, 0.5], [0.3, 0.7, 2.0]),
    ]
}

fn near(what: &str, found: f64, wanted: f64, relative: f64) {
    let error = (found - wanted).abs();
    assert!(
        error <= relative * wanted.abs().max(1.0),
        "{what}: {found}, not {wanted}"
    );
}

fn hole() -> BlindHole {
    BlindHole {
        centre: [3.0, 2.5],
        radius: 1.0,
        depth: 2.0,
    }
}

fn solids(place: &Frame) -> [(&'static str, TestBody); 3] {
    [
        ("box", block([2.0, 3.0, 5.0], place, tolerance()).unwrap()),
        ("cylinder", cylinder(2.0, 3.0, place, tolerance()).unwrap()),
        (
            "holed box",
            block_with_blind_hole([6.0, 5.0, 4.0], hole(), place, tolerance()).unwrap(),
        ),
    ]
}

#[test]
fn an_integer_cornered_box_has_its_exact_volume_and_area() {
    let built = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    assert_eq!(volume(&built.body).unwrap(), 30.0);
    assert_eq!(area(&built.body).unwrap(), 62.0);
}

#[test]
fn volume_and_area_equal_the_closed_forms() {
    for (i, place) in placements().iter().enumerate() {
        for (name, built) in solids(place) {
            let what = format!("{name} {i}");
            near(
                &what,
                volume(&built.body).unwrap(),
                built.facts.volume,
                1e-9,
            );
            near(&what, area(&built.body).unwrap(), built.facts.area, 1e-11);
        }
    }
}

#[test]
fn a_rigid_motion_does_not_change_the_measure() {
    let at_rest = solids(&world());
    for place in &placements()[1..] {
        for ((name, rest), (_, moved)) in at_rest.iter().zip(solids(place)) {
            near(
                name,
                volume(&moved.body).unwrap(),
                volume(&rest.body).unwrap(),
                1e-9,
            );
            near(
                name,
                area(&moved.body).unwrap(),
                area(&rest.body).unwrap(),
                1e-9,
            );
        }
    }
}

#[test]
fn the_oracle_agrees_with_the_areas_of_topology() {
    for (name, built) in solids(&world()) {
        let measured = built.body.area(&MeasureOptions::default()).unwrap();
        near(name, area(&built.body).unwrap(), measured.value(), 1e-9);
    }
}

#[test]
fn an_inverted_body_has_the_negative_volume_and_the_same_area() {
    let mut built = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    built.body.invert().unwrap();
    assert_eq!(volume(&built.body).unwrap(), -30.0);
    assert_eq!(area(&built.body).unwrap(), 62.0);
}

#[test]
fn a_function_integrates_over_a_face_with_a_hole() {
    let built = block_with_blind_hole([6.0, 5.0, 4.0], hole(), &world(), tolerance()).unwrap();
    let top = built
        .body
        .faces()
        .iter()
        .find(|(_, face)| face.inner_loops().len() == 1)
        .map(|(h, _)| h)
        .unwrap();
    let ones = face_integral(&built.body, top, &|_, _| 1.0).unwrap();
    near("top", ones, 30.0 - PI, 1e-12);
    // The integrand sees the point: x over the top face is 3 per mm² of the
    // block's top, less the hole, which is centred at x = 3.
    let moment = face_integral(&built.body, top, &|p, _| p.x).unwrap();
    near("moment", moment, 90.0 - 3.0 * PI, 1e-12);
}

#[test]
fn the_solid_angle_is_4_pi_inside_and_0_outside() {
    for (i, place) in placements().iter().enumerate() {
        let inside: [Point3; 3] = [
            point(1.0, 1.5, 2.5),
            point(0.5, 0.0, 1.0),
            point(1.0, 0.0, 1.5),
        ];
        let boxed = block([2.0, 3.0, 5.0], place, tolerance()).unwrap();
        let to_world = |p: Point3| {
            place.origin() + place.x_axis() * p.x + place.y_axis() * p.y + place.z_axis() * p.z
        };
        let first = to_world(inside[0]);
        near(
            "box",
            solid_angle(&boxed.body, &first).unwrap(),
            4.0 * PI,
            1e-9,
        );
        assert!(contains(&boxed.body, &first).unwrap(), "box {i}");
        let out = to_world(point(1.0, 1.5, 6.0));
        near(
            "box out",
            solid_angle(&boxed.body, &out).unwrap(),
            0.0,
            1e-9,
        );
        assert!(!contains(&boxed.body, &out).unwrap(), "box {i}");
    }
}

#[test]
fn a_cylinder_and_a_box_with_a_hole_are_judged_by_the_angle() {
    let tube = cylinder(2.0, 3.0, &world(), tolerance()).unwrap();
    let on_axis = point(0.0, 0.0, 1.5);
    near(
        "cylinder",
        solid_angle(&tube.body, &on_axis).unwrap(),
        4.0 * PI,
        1e-9,
    );
    let near_wall = point(1.9, 0.0, 1.5);
    assert!(contains(&tube.body, &near_wall).unwrap());
    // Across the seam.
    assert!(contains(&tube.body, &point(1.9, 0.01, 1.5)).unwrap());
    assert!(!contains(&tube.body, &point(2.1, 0.0, 1.5)).unwrap());
    assert!(!contains(&tube.body, &point(0.0, 0.0, 3.5)).unwrap());

    let holed = block_with_blind_hole([6.0, 5.0, 4.0], hole(), &world(), tolerance()).unwrap();
    // In the hole is outside the solid; under its floor is inside.
    near(
        "in the hole",
        solid_angle(&holed.body, &point(3.0, 2.5, 3.0)).unwrap(),
        0.0,
        1e-9,
    );
    assert!(contains(&holed.body, &point(3.0, 2.5, 1.0)).unwrap());
    assert!(contains(&holed.body, &point(0.5, 0.5, 3.5)).unwrap());
}

/// What a point on the boundary of a body whose faces there are flat gets: the
/// part of the full sphere that the body covers about it. 2π on a face, π on an
/// edge of a box, π/2 at a corner. A point exactly on a face is not inside, nor
/// outside: `contains` is not asked about it.
#[test]
fn a_point_on_a_flat_boundary_gets_the_fraction_the_body_covers() {
    let boxed = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    let cases = [
        ("face", point(1.0, 1.5, 0.0), TAU),
        ("far face", point(2.0, 1.0, 4.0), TAU),
        ("edge", point(1.0, 0.0, 0.0), PI),
        ("far edge", point(2.0, 3.0, 2.0), PI),
        ("corner", point(0.0, 0.0, 0.0), PI / 2.0),
        ("far corner", point(2.0, 3.0, 5.0), PI / 2.0),
    ];
    for (what, p, wanted) in cases {
        near(what, solid_angle(&boxed.body, &p).unwrap(), wanted, 1e-9);
    }
}

/// Points on the face `z = 0` whose coordinates are those of a sample of the
/// integrals, or next to one. The field there has no bound off the face's own
/// direction, and on a tilted face its part across the face is only rounding.
#[test]
fn a_point_on_a_flat_face_at_a_sample_of_the_integrals_sees_half_the_sphere() {
    let cases = [
        ([160.0, 1.6, 1.6], [145.0, 0.1]),
        ([320.0, 1.6, 1.6], [290.0, 0.1]),
        ([160.0, 1.6, 1.6], [85.0, 0.7]),
        ([32.0, 33.6, 0.01], [17.0, 14.7]),
        ([1600.0, 11.2, 11.2], [850.0, 0.7]),
        ([32.0, 0.8, 1.0], [29.0, 0.05]),
        ([5.6, 0.8, 1.0], [5.075, 0.05]),
    ];
    let steps = [
        [0.0, 0.0],
        [1e-9, 0.0],
        [0.0, -1e-9],
        [1e-7, 0.0],
        [0.0, -1e-7],
        [1e-5, 0.0],
        [0.0, -1e-5],
    ];
    for (i, place) in placements().iter().enumerate() {
        for (size, [x, y]) in cases {
            let boxed = block(size, place, tolerance()).unwrap();
            for [dx, dy] in steps {
                let p = place.origin() + place.x_axis() * (x + dx) + place.y_axis() * (y + dy);
                let found = solid_angle(&boxed.body, &p);
                assert!(
                    found.is_ok_and(|a| (a - TAU).abs() <= 1e-9 * TAU),
                    "({x}, {y}) + ({dx}, {dy}) on {size:?}, placement {i}: {found:?}"
                );
            }
        }
    }
}

/// The function is infinite for a normal in the plane of the face, which it is
/// never given by the surface itself.
#[test]
fn a_function_that_is_finite_only_for_the_faces_own_normal_integrates() {
    let boxed = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    let found: Vec<f64> = boxed
        .body
        .faces()
        .iter()
        .filter_map(|(face, _)| face_integral(&boxed.body, face, &|_, n| n.dot(n) / n.z.abs()).ok())
        .collect();
    assert_eq!(found.len(), 2, "the top and the bottom: {found:?}");
    for value in found {
        near("n . n / |n_z|", value, 6.0, 1e-12);
    }
}

/// Each point is `d` from a face, an edge or a corner, inside or outside. The
/// angle is within 1e-5 of 4π or 0, and so is on the right side of 2π.
fn check_near_the_box(d: f64) {
    let boxed = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    let inside = [
        point(1.0, 1.5, d),
        point(d, 1.5, 2.5),
        point(d, d, 2.5),
        point(d, d, d),
        point(2.0 - d, 3.0 - d, 5.0 - d),
    ];
    let outside = [
        point(1.0, 1.5, -d),
        point(-d, 1.5, 2.5),
        point(-d, -d, 2.5),
        point(-d, -d, -d),
        point(2.0 + d, 3.0 + d, 5.0 + d),
    ];
    for p in inside {
        let angle = solid_angle(&boxed.body, &p).unwrap();
        near(&format!("{p:?} at {d}"), angle, 4.0 * PI, 1e-5);
        assert!(contains(&boxed.body, &p).unwrap(), "{p:?} at {d}");
    }
    for p in outside {
        let angle = solid_angle(&boxed.body, &p).unwrap();
        near(&format!("{p:?} at {d}"), angle, 0.0, 1e-5);
        assert!(!contains(&boxed.body, &p).unwrap(), "{p:?} at {d}");
    }
}

#[test]
fn a_thousandth_of_a_mm_inside_and_outside_a_face_edge_and_corner() {
    check_near_the_box(1e-3);
}

#[test]
fn a_ten_millionth_of_a_mm_inside_and_outside_a_face_edge_and_corner() {
    check_near_the_box(1e-7);
}

#[test]
fn just_inside_and_just_outside_a_curved_wall() {
    let tube = cylinder(2.0, 3.0, &world(), tolerance()).unwrap();
    for d in [1e-3, 1e-7] {
        assert!(contains(&tube.body, &point(2.0 - d, 0.0, 1.5)).unwrap());
        assert!(!contains(&tube.body, &point(2.0 + d, 0.0, 1.5)).unwrap());
        assert!(contains(&tube.body, &point(0.0, 2.0 - d, 1.5)).unwrap());
        assert!(!contains(&tube.body, &point(0.0, -2.0 - d, 1.5)).unwrap());
    }
}

#[test]
fn a_point_that_runs_out_of_time_is_an_error_and_not_a_hang() {
    let boxed = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    let found = solid_angle_within(&boxed.body, &point(1.0, 1.5, 2.5), Duration::ZERO);
    assert_eq!(found, Err(OracleError::TimedOut));
}

#[test]
fn a_point_one_ten_millionth_of_a_mm_off_a_face_is_judged_in_time() {
    let boxed = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap();
    let budget = Duration::from_secs(20);
    for (p, inside) in [
        (point(1.0, 1.5, 1e-7), true),
        (point(1.0, 1.5, -1e-7), false),
        (point(2.0 - 1e-7, 1.5, 2.5), true),
        (point(2.0 + 1e-7, 1.5, 2.5), false),
    ] {
        let angle = solid_angle_within(&boxed.body, &p, budget).unwrap();
        near("near", angle, if inside { 4.0 * PI } else { 0.0 }, 1e-4);
    }
}

#[test]
fn a_point_on_the_axis_of_a_tall_tube_is_refused_not_guessed() {
    // Every point of the ring of the wall at the same height is nearest.
    let tube = cylinder(1.0, 10.0, &world(), tolerance()).unwrap();
    let found = solid_angle_within(&tube.body, &point(0.0, 0.0, 5.0), Duration::from_secs(20));
    assert_eq!(found, Err(OracleError::Ambiguous));
}

/// A point in the body and one outside it, in the body's own axes, near its
/// surface and far from it.
fn samples() -> [Vec<([f64; 3], bool)>; 3] {
    [
        vec![
            ([1.0, 1.5, 2.5], true),
            ([1.0, 1.5, 1e-4], true),
            ([1.0, 1.5, 6.0], false),
            ([2.0 + 1e-4, 1.5, 2.5], false),
        ],
        vec![
            ([1.9, 0.3, 1.5], true),
            ([0.5, 0.0, 3.0 - 1e-4], true),
            ([2.1, 0.0, 1.5], false),
            ([0.0, 0.0, 3.0 + 1e-4], false),
        ],
        vec![
            ([0.5, 0.5, 3.5], true),
            ([3.0, 2.5, 1.0], true),
            ([3.0, 2.5, 3.0], false),
            ([3.0, 2.5, 4.0 + 1e-4], false),
        ],
    ]
}

#[test]
fn the_solid_angle_and_membership_are_unchanged_by_a_rigid_motion() {
    for (i, place) in placements().iter().enumerate() {
        let to_world = |p: [f64; 3]| {
            place.origin() + place.x_axis() * p[0] + place.y_axis() * p[1] + place.z_axis() * p[2]
        };
        for ((name, built), points) in solids(place).iter().zip(samples()) {
            for (p, inside) in points {
                let at = to_world(p);
                let angle = solid_angle(&built.body, &at).unwrap();
                near(
                    &format!("{name} {i} {p:?}"),
                    angle,
                    if inside { 4.0 * PI } else { 0.0 },
                    1e-5,
                );
                assert_eq!(contains(&built.body, &at).unwrap(), inside, "{name} {i}");
            }
        }
    }
}
