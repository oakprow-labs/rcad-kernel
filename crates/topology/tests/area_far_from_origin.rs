//! M1a: the error of an area or a volume holds for bodies placed far from the
//! origin of the model, through the public API only.
//!
//! Each case is a cylinder or a half-cylinder of random size in a random
//! rotated frame whose origin is a fixed distance from zero. The generator is
//! seeded, so every run measures the same bodies.

use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use rcad_topology::MeasureOptions;
use std::f64::consts::PI;
use test_bodies::{TestBody, cylinder, half_cylinder};

const SEED: u64 = 0x9E37_79B9_7F4A_7C15;
const CASES: usize = 1500;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn between(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * ((self.next() >> 11) as f64 / (1u64 << 53) as f64)
    }

    fn vector(&mut self) -> Vector3 {
        Vector3::new(
            self.between(-1.0, 1.0),
            self.between(-1.0, 1.0),
            self.between(-1.0, 1.0),
        )
    }
}

#[derive(Clone, Copy)]
enum Shape {
    Cylinder,
    HalfCylinder,
}

impl Shape {
    fn body(self, radius: f64, height: f64, frame: &Frame, t: Tolerance) -> TestBody {
        match self {
            Self::Cylinder => cylinder(radius, height, frame, t).unwrap(),
            Self::HalfCylinder => half_cylinder(radius, height, frame, t).unwrap(),
        }
    }

    fn area(self, r: f64, h: f64) -> f64 {
        match self {
            Self::Cylinder => 2.0 * PI * r * (r + h),
            Self::HalfCylinder => PI * r * (r + h) + 2.0 * r * h,
        }
    }

    fn volume(self, r: f64, h: f64) -> f64 {
        match self {
            Self::Cylinder => PI * r * r * h,
            Self::HalfCylinder => 0.5 * PI * r * r * h,
        }
    }
}

/// How many of the cases are measured with an error under how far off they
/// are, for the area and for the volume.
fn misses(shape: Shape, distance: f64) -> (usize, usize, usize) {
    let t = Tolerance::default();
    let mut rng = Rng(SEED ^ distance.to_bits());
    let (mut measured, mut area_misses, mut volume_misses) = (0, 0, 0);
    for _ in 0..CASES {
        let (r, h) = (rng.between(0.5, 30.0), rng.between(0.5, 60.0));
        let (z, x) = (rng.vector(), rng.vector());
        let origin = Point3::new(
            rng.between(-distance, distance),
            rng.between(-distance, distance),
            rng.between(-distance, distance),
        );
        let Ok(frame) = Frame::new(origin, z, x, t) else {
            continue;
        };
        let body = shape.body(r, h, &frame, t).body;
        let target = |exact: f64| MeasureOptions::default().with_error(1e-9 * exact);
        let (area, volume) = (shape.area(r, h), shape.volume(r, h));
        let (Ok(a), Ok(v)) = (body.area(&target(area)), body.volume(&target(volume))) else {
            continue;
        };
        measured += 1;
        area_misses += usize::from((a.value() - area).abs() > a.error());
        volume_misses += usize::from((v.value() - volume).abs() > v.error());
    }
    (measured, area_misses, volume_misses)
}

fn assert_holds(shape: Shape, distance: f64) {
    let (measured, area, volume) = misses(shape, distance);
    assert!(
        measured > CASES * 9 / 10,
        "only {measured} of {CASES} measured"
    );
    assert_eq!(area, 0, "area: {area} of {measured} over at {distance} mm");
    assert_eq!(
        volume, 0,
        "volume: {volume} of {measured} over at {distance} mm"
    );
}

#[test]
fn cylinders_near_the_origin_keep_their_error() {
    for distance in [0.0, 1.0, 10.0] {
        assert_holds(Shape::Cylinder, distance);
        assert_holds(Shape::HalfCylinder, distance);
    }
}

#[test]
fn cylinders_100_mm_away_keep_their_error() {
    assert_holds(Shape::Cylinder, 100.0);
}

#[test]
fn half_cylinders_100_mm_away_keep_their_error() {
    assert_holds(Shape::HalfCylinder, 100.0);
}

#[test]
fn cylinders_1000_mm_away_keep_their_error() {
    assert_holds(Shape::Cylinder, 1000.0);
}

#[test]
fn half_cylinders_1000_mm_away_keep_their_error() {
    assert_holds(Shape::HalfCylinder, 1000.0);
}

#[test]
fn cylinders_10000_mm_away_keep_their_error() {
    assert_holds(Shape::Cylinder, 1e4);
}

#[test]
fn half_cylinders_10000_mm_away_keep_their_error() {
    assert_holds(Shape::HalfCylinder, 1e4);
}

/// Turning a body inside out leaves its area what it was, to within `ulps`
/// roundings of it, and its error still covers how far off it is.
fn assert_inverted_agrees(shape: Shape, distance: f64, ulps: f64) {
    let t = Tolerance::default();
    let mut rng = Rng(SEED ^ distance.to_bits() ^ 1);
    let mut measured = 0;
    for case in 0..CASES / 5 {
        let (r, h) = (rng.between(0.5, 30.0), rng.between(0.5, 60.0));
        let (z, x) = (rng.vector(), rng.vector());
        let origin = Point3::new(
            rng.between(-distance, distance),
            rng.between(-distance, distance),
            rng.between(-distance, distance),
        );
        let Ok(frame) = Frame::new(origin, z, x, t) else {
            continue;
        };
        let mut body = shape.body(r, h, &frame, t).body;
        let exact = shape.area(r, h);
        let options = MeasureOptions::default().with_error(1e-9 * exact);
        let Ok(before) = body.area(&options) else {
            continue;
        };
        body.invert().unwrap();
        let after = body.area(&options).unwrap();
        measured += 1;
        assert!(
            (after.value() - before.value()).abs() <= ulps * f64::EPSILON * exact,
            "case {case} at {distance} mm: {after:?} after {before:?}"
        );
        assert!(
            (after.value() - exact).abs() <= after.error(),
            "case {case} at {distance} mm: {after:?} for {exact}"
        );
    }
    assert!(measured > CASES / 5 * 9 / 10, "only {measured} measured");
}

#[test]
fn an_inverted_cylinder_far_away_has_exactly_the_area_it_had() {
    for distance in [100.0, 1000.0, 1e4] {
        assert_inverted_agrees(Shape::Cylinder, distance, 0.0);
    }
}

#[test]
fn an_inverted_half_cylinder_far_away_has_the_area_it_had() {
    for distance in [100.0, 1000.0, 1e4] {
        // Up to 2.4 roundings apart in these cases.
        assert_inverted_agrees(Shape::HalfCylinder, distance, 8.0);
    }
}
