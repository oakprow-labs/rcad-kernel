//! S9: every solid that `extrude_solid` and `revolve_solid` build is the right
//! way out, and `Body::validate_geometry` finds the same solid turned over.

use crate::extrude::{Outline, line, outlines, placed, placed_outlines, profile, solid, vectors};
use crate::revolve::{ANGLES, Axis, Section, upright};
use crate::{revolve, revolve_on_axis};
use construct::Profile;
use geometry::{Point3, RigidTransform, Vector3};
use kernel::LayeredBody;
use numeric::Tolerance;
use std::f64::consts::TAU;
use test_bodies::placements::Placements;
use topology::{Body, GeometricError, Measure};

/// The volume of the body's one shell, measured for its sign.
fn signed_volume(body: &Body) -> Measure {
    let mut shells = body.shells().iter();
    let (shell, _) = shells.next().unwrap();
    assert!(shells.next().is_none());
    body.signed_shell_volume(shell).unwrap()
}

/// That the solid passes, that it is refused once inverted, and that its volume
/// has this value both ways.
fn check(built: LayeredBody, volume: f64, what: &str) {
    let (mut body, _) = built.into_parts();
    let t = Tolerance::default();
    let measured = signed_volume(&body);
    let slack = measured.error() + 1e-6 * volume;
    assert!(
        (measured.value() - volume).abs() <= slack,
        "{what}: {measured:?}"
    );
    assert_eq!(body.validate_geometry(t), Ok(()), "{what}");

    body.invert().unwrap();
    match body.validate_geometry(t) {
        Err(GeometricError::ShellInsideOut { volume: found, .. }) => {
            assert_eq!(found, signed_volume(&body), "{what}");
            assert!((found.value() + volume).abs() <= slack, "{what}: {found:?}");
        }
        other => panic!("{what}: {other:?}"),
    }
}

#[test]
fn every_extruded_solid_is_the_right_way_out() {
    for Outline { name, curves, area } in outlines() {
        let profile = profile(curves);
        for vector in vectors() {
            let what = format!("{name} {vector:?}");
            check(solid(&profile, vector), area * vector.z.abs(), &what);
        }
    }
}

/// Up to 1 km from the origin.
#[test]
fn every_extruded_solid_far_from_the_origin_is_the_right_way_out() {
    let places = Placements::new(9, 100.0, Tolerance::default()).unwrap();
    for (to, outline, profile) in placed_outlines(places) {
        for vector in vectors() {
            let along = to.apply_vector(vector).unwrap();
            let what = format!("{} {vector:?} at {to:?}", outline.name);
            check(solid(&profile, along), outline.area * vector.z.abs(), &what);
        }
    }
}

fn check_turns(axis: &Axis, profile: &Profile, section: &Section, full: bool) {
    for angle in ANGLES.into_iter().chain(full.then_some(TAU)) {
        let what = format!("{} {axis:?} {angle}", section.name);
        check(axis.solid(profile, angle), angle * section.moment, &what);
    }
}

/// The far axis is up to 1 km from the origin.
#[test]
fn every_revolved_solid_is_the_right_way_out() {
    let mut places = Placements::new(10, 100.0, Tolerance::default()).unwrap();
    let to = RigidTransform::new(places.general());
    let clear = revolve::sections().into_iter().map(|s| (s, false));
    let on_axis = revolve_on_axis::sections().into_iter().map(|s| (s, true));
    for (section, full) in clear.chain(on_axis) {
        for axis in [upright(), upright().reversed()] {
            let here = axis.outline(&section.corners);
            let there = here.iter().map(|curve| placed(curve, &to)).collect();
            check_turns(&axis, &profile(here), &section, full);
            check_turns(&axis.moved(&to), &profile(there), &section, full);
        }
    }
}

/// A wall about as thin as a profile can be, bent nearly all the way round a
/// circle of radius 100 or standing on a straight line.
#[test]
fn a_wall_as_thin_as_the_tolerance_is_the_right_way_out() {
    let thin = 2.1e-5;
    let axis = upright();
    let ring = axis.profile(&[
        [100.0, 0.0],
        [100.0 + thin, 0.0],
        [100.0 + thin, 2.0],
        [100.0, 2.0],
    ]);
    check(
        axis.solid(&ring, 6.2),
        6.2 * thin * 2.0 * (100.0 + thin / 2.0),
        "ring",
    );

    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let foot = [at(0.0, 0.0), at(100.0, 0.0), at(100.0, thin), at(0.0, thin)];
    let strip = (0..4).map(|i| line(foot[i], foot[(i + 1) % 4])).collect();
    let strip = profile(strip);
    check(
        solid(&strip, Vector3::new(0.0, 30.0, 100.0)),
        1e4 * thin,
        "wall",
    );
}
