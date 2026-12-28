//! M1 part 1: the area of a face, a shell and a body, by integrals on the
//! exact shapes, through the public API only.

use geometry::{Frame, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, Face, Handle, Measure, MeasureError, MeasureOptions};
use std::f64::consts::PI;
use test_bodies::world;
use test_bodies::{BlindHole, TestBody, block, block_with_blind_hole, cylinder, half_cylinder};

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn moved() -> Frame {
    Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, 1.0, -2.0),
        tolerance(),
    )
    .unwrap()
}

fn options() -> MeasureOptions {
    MeasureOptions::default().with_error(1e-9)
}

/// The area is the closed form, and the error returned is at least how far off
/// it is.
fn assert_area(body: &Body, expected: f64) {
    let measured = body.area(&options()).unwrap();
    let off = (measured.value() - expected).abs();
    assert!(
        off <= measured.error(),
        "off by {off}, error {}",
        measured.error()
    );
    assert!(measured.error() <= 1e-9, "error {}", measured.error());
}

fn bodies() -> Vec<TestBody> {
    let mut all = Vec::new();
    for placement in [world(), moved()] {
        let t = tolerance();
        all.push(block([3.0, 4.0, 5.0], &placement, t).unwrap());
        all.push(cylinder(2.0, 7.0, &placement, t).unwrap());
        all.push(half_cylinder(2.0, 7.0, &placement, t).unwrap());
        let hole = BlindHole {
            centre: [5.0, 6.0],
            radius: 1.5,
            depth: 2.0,
        };
        all.push(block_with_blind_hole([10.0, 12.0, 6.0], hole, &placement, t).unwrap());
    }
    all
}

#[test]
fn the_area_of_each_test_body_is_its_closed_form_in_either_placement() {
    for made in bodies() {
        assert_area(&made.body, made.facts.area);
    }
}

#[test]
fn a_body_has_the_area_of_its_shells_and_a_shell_that_of_its_faces() {
    for made in bodies() {
        let body = &made.body;
        let (shell, _) = body.shells().iter().next().unwrap();
        let by_shell = body.shell_area(shell, &options()).unwrap();
        let by_faces: f64 = body
            .faces()
            .iter()
            .map(|(face, _)| body.face_area(face, &options()).unwrap().value())
            .sum();
        assert!((by_shell.value() - by_faces).abs() <= by_shell.error());
        let whole = body.area(&options()).unwrap();
        assert!((whole.value() - by_shell.value()).abs() <= whole.error());
    }
}

#[test]
fn a_face_with_a_hole_has_the_area_inside_less_the_hole() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 1.5,
        depth: 2.0,
    };
    let made = block_with_blind_hole([10.0, 12.0, 6.0], hole, &world(), tolerance()).unwrap();
    let top = made
        .body
        .faces()
        .iter()
        .find(|(_, face)| !face.inner_loops().is_empty())
        .unwrap()
        .0;
    let area = made.body.face_area(top, &options()).unwrap();
    let expected = 10.0 * 12.0 - PI * 1.5 * 1.5;
    assert!((area.value() - expected).abs() <= area.error());
}

#[test]
fn turning_a_body_inside_out_leaves_its_area() {
    for mut made in bodies() {
        let before = made.body.area(&options()).unwrap();
        made.body.invert().unwrap();
        let after = made.body.area(&options()).unwrap();
        assert!((before.value() - after.value()).abs() <= before.error() + after.error());
        assert!(after.value() > 0.0);
    }
}

#[test]
fn an_open_shell_has_an_area() {
    let mut made = block([3.0, 4.0, 5.0], &world(), tolerance()).unwrap();
    let top = made
        .body
        .faces()
        .iter()
        .find(|(_, face)| {
            let surface: &dyn Surface = face.surface();
            surface
                .as_any()
                .downcast_ref::<Plane>()
                .is_some_and(|p| (p.frame().origin().z - 5.0).abs() < 1e-9)
        })
        .unwrap()
        .0;
    made.body.remove_face(top).unwrap();
    assert_area(&made.body, made.facts.area - 12.0);
}

#[test]
fn the_error_never_falls_below_the_true_one_over_a_range_of_sizes() {
    for radius in [1e-3, 0.5, 3.0, 250.0, 1e4] {
        let made = cylinder(radius, 2.0 * radius, &world(), tolerance()).unwrap();
        let measured = made
            .body
            .area(&MeasureOptions::default().with_error(1e30))
            .unwrap();
        let off = (measured.value() - made.facts.area).abs();
        assert!(
            off <= measured.error(),
            "radius {radius}: off {off}, error {}",
            measured.error()
        );
    }
}

fn cap_of_cylinder(body: &Body) -> Handle<Face> {
    body.faces()
        .iter()
        .find(|(_, face)| face.surface().as_any().downcast_ref::<Plane>().is_some())
        .unwrap()
        .0
}

#[test]
fn a_target_at_what_n_points_reach_stops_at_n_and_just_under_does_not() {
    let radius = 3.0;
    let made = cylinder(radius, 2.0, &world(), tolerance()).unwrap();
    let cap = cap_of_cylinder(&made.body);
    let truth = PI * radius * radius;
    let mut reached = Vec::new();
    for points in [8_usize, 16, 32] {
        let capped = MeasureOptions::default()
            .with_error(0.0)
            .with_max_points(points);
        let Err(MeasureError::ErrorNotReached(best)) = made.body.face_area(cap, &capped) else {
            panic!("a target of 0 must not be reached with {points} points");
        };
        assert!(
            (best.value() - truth).abs() <= best.error(),
            "{points} points"
        );
        reached.push((points, best.error()));
    }
    assert!(reached[0].1 > reached[1].1, "{reached:?}");
    for (points, error) in reached {
        let with = |target: f64| {
            let o = MeasureOptions::default()
                .with_error(target)
                .with_max_points(points);
            made.body.face_area(cap, &o)
        };
        let at = with(error).unwrap();
        assert_eq!(at.error(), error, "at, {points} points");
        assert!(with(error.next_up()).is_ok(), "just over, {points} points");
        assert!(
            matches!(
                with(error.next_down()),
                Err(MeasureError::ErrorNotReached(_))
            ),
            "just under, {points} points"
        );
    }
}

#[test]
fn a_target_just_under_what_the_cap_reaches_is_met_by_more_points() {
    let made = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    let cap = cap_of_cylinder(&made.body);
    let at = |points: usize| {
        let o = MeasureOptions::default()
            .with_error(0.0)
            .with_max_points(points);
        match made.body.face_area(cap, &o) {
            Err(MeasureError::ErrorNotReached(best)) => best.error(),
            other => panic!("{other:?}"),
        }
    };
    let (e8, e16) = (at(8), at(16));
    let o = MeasureOptions::default()
        .with_error(e8.next_down())
        .with_max_points(16);
    assert_eq!(made.body.face_area(cap, &o).unwrap().error(), e16);
}

#[test]
fn options_are_checked() {
    let made = block([1.0, 1.0, 1.0], &world(), tolerance()).unwrap();
    for bad in [
        MeasureOptions::default().with_error(-1.0),
        MeasureOptions::default().with_error(f64::NAN),
        MeasureOptions::default().with_max_points(7),
    ] {
        assert!(matches!(
            made.body.area(&bad),
            Err(MeasureError::InvalidOptions)
        ));
    }
    let boundary = MeasureOptions::default().with_error(1.0).with_max_points(8);
    assert!(made.body.area(&boundary).is_ok());
}

#[test]
fn a_removed_face_is_a_stale_handle() {
    let mut made = block([1.0, 1.0, 1.0], &world(), tolerance()).unwrap();
    let (face, _) = made.body.faces().iter().next().unwrap();
    made.body.remove_face(face).unwrap();
    assert_eq!(
        made.body.face_area(face, &options()),
        Err(MeasureError::Topology(
            rcad_topology::TopologyError::StaleHandle
        ))
    );
}

#[test]
fn a_measure_that_is_not_finite_is_non_finite() {
    let error = MeasureError::NonFinite;
    assert_eq!(format!("{error:?}"), "NonFinite");
    assert!(error.to_string().contains("finite"));
}

#[test]
fn the_achieved_error_is_the_results_and_the_target_the_options() {
    let made = block([1.0, 1.0, 1.0], &world(), tolerance()).unwrap();
    let options = MeasureOptions::default().with_error(1e-3);
    let measured = made.body.area(&options).unwrap();
    assert_eq!(options.error(), 1e-3);
    assert!(measured.error() <= options.error());
}

/// The faces' best areas at a share of the target, added in order, as the
/// whole is.
fn sum_of_faces(body: &Body, faces: &[Handle<Face>], share: &MeasureOptions) -> (f64, f64) {
    faces.iter().fold((0.0, 0.0), |(value, error), &face| {
        let best = match body.face_area(face, share) {
            Ok(measured) | Err(MeasureError::ErrorNotReached(measured)) => measured,
            Err(other) => panic!("{other:?}"),
        };
        (value + best.value(), error + best.error())
    })
}

fn assert_whole_best(result: Result<Measure, MeasureError>, exact: f64, faces: (f64, f64)) {
    let Err(MeasureError::ErrorNotReached(best)) = result else {
        panic!("{result:?}");
    };
    assert!(
        (best.value() - exact).abs() <= best.error(),
        "value {}, error {}",
        best.value(),
        best.error()
    );
    assert_eq!((best.value(), best.error()), faces);
}

#[test]
fn an_area_that_misses_its_target_carries_the_best_of_the_whole_body() {
    let made = block([1.0, 2.0, 3.0], &world(), tolerance()).unwrap();
    let none = MeasureOptions::default().with_error(0.0);
    let faces: Vec<_> = made.body.faces().iter().map(|(face, _)| face).collect();
    let expected = sum_of_faces(&made.body, &faces, &none);
    assert_whole_best(made.body.area(&none), 22.0, expected);
}

#[test]
fn a_shell_area_that_misses_its_target_carries_the_best_of_the_whole_shell() {
    let made = block([1.0, 2.0, 3.0], &world(), tolerance()).unwrap();
    let (shell, faces) = made.body.shells().iter().next().unwrap();
    let none = MeasureOptions::default().with_error(0.0);
    let expected = sum_of_faces(&made.body, faces.faces(), &none);
    assert_whole_best(made.body.shell_area(shell, &none), 22.0, expected);
}

/// What each count of points up to `max_points` reaches, when no count meets
/// a target of 0: the best of them, so never worse with more points allowed.
#[test]
fn allowing_more_points_never_gives_a_worse_best_measure() {
    let made = block([1.0, 2.0, 3.0], &world(), tolerance()).unwrap();
    let curved = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    for body in [&made.body, &curved.body] {
        for (face, _) in body.faces().iter() {
            let mut previous = f64::INFINITY;
            for points in [8, 16, 32, 64, 128, 256, 512, 1024] {
                let o = MeasureOptions::default()
                    .with_error(0.0)
                    .with_max_points(points);
                let Err(MeasureError::ErrorNotReached(best)) = body.face_area(face, &o) else {
                    panic!("{points} points");
                };
                assert!(
                    best.error() <= previous,
                    "{points} points: {} after {previous}",
                    best.error()
                );
                previous = best.error();
            }
        }
    }
}

fn capped(target: f64) -> MeasureOptions {
    MeasureOptions::default()
        .with_error(target)
        .with_max_points(16)
}

#[test]
fn faces_converging_at_different_rates_meet_a_target_their_sum_meets() {
    let made = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    let faces: Vec<_> = made.body.faces().iter().map(|(face, _)| face).collect();
    let best_sum: f64 = faces
        .iter()
        .map(|&face| match made.body.face_area(face, &capped(0.0)) {
            Err(MeasureError::ErrorNotReached(best)) => best.error(),
            other => panic!("{other:?}"),
        })
        .sum();
    let target = best_sum * 1.05;
    let share = capped(target / faces.len() as f64);
    let (_, error) = sum_of_faces(&made.body, &faces, &share);
    assert!(error <= target, "the faces add up to {error}");
    let missed = faces
        .iter()
        .any(|&face| made.body.face_area(face, &share).is_err());
    assert!(missed, "every face met its share");
    let exact = 2.0 * PI * 9.0 + 2.0 * PI * 3.0 * 2.0;
    let area = made.body.area(&capped(target)).unwrap();
    assert!(area.error() <= target);
    assert!((area.value() - exact).abs() <= area.error());
    let (shell, _) = made.body.shells().iter().next().unwrap();
    assert!(made.body.shell_area(shell, &capped(target)).is_ok());
}

#[test]
fn a_sum_just_over_the_target_still_fails_with_a_payload_above_it() {
    let made = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    let faces: Vec<_> = made.body.faces().iter().map(|(face, _)| face).collect();
    let best_sum: f64 = faces
        .iter()
        .map(|&face| match made.body.face_area(face, &capped(0.0)) {
            Err(MeasureError::ErrorNotReached(best)) => best.error(),
            other => panic!("{other:?}"),
        })
        .sum();
    let target = best_sum / 2.0;
    let (shell, _) = made.body.shells().iter().next().unwrap();
    for result in [
        made.body.area(&capped(target)),
        made.body.shell_area(shell, &capped(target)),
    ] {
        let Err(MeasureError::ErrorNotReached(best)) = result else {
            panic!("{result:?}");
        };
        assert!(best.error() > target);
    }
}
