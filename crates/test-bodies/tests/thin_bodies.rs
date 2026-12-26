//! Bodies far from the origin whose volume is small against the rounding of
//! their coordinates: thin plates, a needle and a tilted box.

use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use test_bodies::block;
use test_bodies::measure::{area, volume};

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let vector = |[a, b, c]: [f64; 3]| Vector3::new(a, b, c);
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        vector(z),
        vector(x),
        Tolerance::default(),
    )
    .unwrap()
}

#[track_caller]
fn measures(size: [f64; 3], origin: [f64; 3]) {
    let place = frame(origin, [1.0, -2.0, 0.5], [0.3, 0.7, 2.0]);
    measures_in(size, origin, &place);
}

#[track_caller]
fn measures_in(size: [f64; 3], origin: [f64; 3], place: &Frame) {
    let built = block(size, place, Tolerance::default()).unwrap();
    let far = origin.iter().fold(0.0_f64, |most, c| most.max(c.abs()));
    let thinnest = size.iter().fold(f64::INFINITY, |least, &c| least.min(c));
    let relative = 1e-9 + 16.0 * f64::EPSILON * far / thinnest;
    for (what, found, wanted) in [
        ("volume", volume(&built.body), built.facts.volume),
        ("area", area(&built.body), built.facts.area),
    ] {
        assert!(
            found.is_ok_and(|x| (x - wanted).abs() <= relative * wanted),
            "{what} of {size:?} at {origin:?}: {found:?}, not {wanted}"
        );
    }
}

#[test]
fn a_tilted_box_far_out_is_measured() {
    let origin = [7e5, -3e4, 12.5];
    measures([10.0, 20.0, 30.0], origin);
    // The tilt of the round trip's boxes.
    let place = frame(origin, [1.0, 2.0, 3.0], [3.0, 0.0, -1.0]);
    measures_in([10.0, 20.0, 30.0], origin, &place);
}

#[test]
fn a_thin_plate_far_out_is_measured() {
    measures([100.0, 100.0, 0.1], [7e5, -3e4, 12.5]);
    measures([100.0, 100.0, 0.01], [1e3, -30.0, 12.5]);
    measures([1000.0, 1000.0, 1.0], [1e6, 1e6, 1e6]);
}

#[test]
fn a_needle_far_out_is_measured() {
    measures([1000.0, 0.1, 0.1], [7e5, -3e4, 12.5]);
}
