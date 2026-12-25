//! Bodies far from the origin whose volume is small against the rounding of
//! their coordinates: thin plates, a needle and a tilted box.

use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use test_bodies::block;
use test_bodies::measure::{area, volume};

fn tilted(origin: [f64; 3]) -> Frame {
    let [x, y, z] = origin;
    Frame::new(
        Point3::new(x, y, z),
        Vector3::new(1.0, -2.0, 0.5),
        Vector3::new(0.3, 0.7, 2.0),
        Tolerance::default(),
    )
    .unwrap()
}

#[track_caller]
fn measures(size: [f64; 3], origin: [f64; 3]) {
    let built = block(size, &tilted(origin), Tolerance::default()).unwrap();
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
    measures([10.0, 20.0, 30.0], [7e5, -3e4, 12.5]);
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
