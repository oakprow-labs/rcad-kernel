//! The nearest point of an ellipse arc to a point on, or a rounding error off,
//! an axis: the foot at angle 0 is found whatever the sign of that error.
//!
//! Oracles: a point moved outwards from a vertex along its axis has that vertex
//! as its nearest point; other cases are compared with dense sampling.

use numeric::Tolerance;
use rcad_geometry::{Curve, Ellipse, Frame, GeometryError, ParameterRange, Point3, Vector3};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, tol()).unwrap()
}

fn world() -> Frame {
    frame(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    )
}

const SHAPES: [(f64, f64); 6] = [
    (5.0, 3.0),
    (3.0, 5.0),
    (5.0, 5.0),
    (5.0, 4.999_999),
    (5.0, 0.1),
    (0.1, 5.0),
];

const SCALES: [f64; 4] = [1e-3, 1.0, 100.0, 1e4];

const NOISE: [f64; 13] = [
    0.0, 1e-30, -1e-30, 1e-18, -1e-18, 1e-17, -1e-17, 1e-16, -1e-16, 4e-16, -4e-16, 1e-12, -1e-12,
];

/// The point half a radius outside the vertex at `quarter` quarter turns, moved
/// `noise` radii sideways, with the distance of that vertex from it.
fn outside_vertex(a: f64, b: f64, quarter: usize, noise: f64) -> (f64, f64, f64) {
    let side = noise * a.max(b);
    match quarter {
        0 => (1.5 * a, side, 0.5 * a),
        1 => (side, 1.5 * b, 0.5 * b),
        2 => (-1.5 * a, side, 0.5 * a),
        _ => (side, -1.5 * b, 0.5 * b),
    }
}

#[test]
fn the_reported_point_just_below_the_major_axis() {
    let e = Ellipse::new(world(), 5.0, 3.0, range(-1.0, 1.0), tol()).unwrap();
    let n = e
        .nearest_point(Point3::new(4.5, -1e-17, 0.0), tol())
        .unwrap();
    assert!((n.distance - 0.5).abs() <= 1e-12, "{}", n.distance);
    assert!(n.parameter.abs() <= 1e-12, "{}", n.parameter);
}

#[test]
fn every_quarter_angle_inside_an_arc_is_found_whatever_the_noise() {
    for (a, b) in SHAPES {
        for scale in SCALES {
            let (a, b) = (a * scale, b * scale);
            for quarter in 0..4 {
                let at = quarter as f64 * FRAC_PI_2;
                for turn in [-TAU, 0.0, TAU] {
                    let domain = range(at + turn - 1.0, at + turn + 0.7);
                    let e = Ellipse::new(world(), a, b, domain, tol()).unwrap();
                    for noise in NOISE {
                        let (x, y, expected) = outside_vertex(a, b, quarter, noise);
                        let n = e.nearest_point(Point3::new(x, y, 0.0), tol()).unwrap();
                        let what = format!("{a} {b} quarter {quarter} turn {turn} noise {noise}");
                        assert!(
                            (n.distance - expected).abs() <= 1e-9 * expected,
                            "{what}: {} vs {expected}",
                            n.distance
                        );
                        assert!(
                            (n.parameter - at - turn).abs() <= 1e-9,
                            "{what}: {}",
                            n.parameter
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_point_inside_the_vertex_and_past_the_evolute() {
    for (a, b) in [(5.0, 3.0), (5.0, 4.999_999), (5.0, 2.0)] {
        let x = 0.5 * ((a * a - b * b) / a + a);
        let e = Ellipse::new(world(), a, b, range(-1.0, 1.0), tol()).unwrap();
        for noise in NOISE {
            let n = e
                .nearest_point(Point3::new(x, noise * a, 0.0), tol())
                .unwrap();
            assert!((n.distance - (a - x)).abs() <= 1e-9, "{a} {b} {noise}");
        }
    }
}

#[test]
fn an_arc_ending_at_before_or_after_angle_zero() {
    let ends = [-1e-6, -1e-12, -1e-16, 0.0, 1e-16, 1e-12, 1e-6];
    for (a, b) in SHAPES {
        for end in ends {
            for domain in [range(end, 1.0), range(-1.0, end)] {
                let e = Ellipse::new(world(), a, b, domain, tol()).unwrap();
                for noise in NOISE {
                    let (x, y, expected) = outside_vertex(a, b, 0, noise);
                    let n = e.nearest_point(Point3::new(x, y, 0.0), tol()).unwrap();
                    assert!(
                        (n.distance - expected).abs() <= 1e-9 * a.max(1.0),
                        "{a} {b} {domain:?} {noise}: {}",
                        n.distance
                    );
                    assert!(domain.start() <= n.parameter && n.parameter <= domain.end());
                }
            }
        }
    }
}

#[test]
fn a_point_exactly_on_the_axis_of_a_full_turn_keeps_parameter_zero() {
    for (a, b) in SHAPES {
        let e = Ellipse::new(world(), a, b, ParameterRange::FULL_TURN, tol()).unwrap();
        let n = e
            .nearest_point(Point3::new(1.5 * a, 0.0, 0.0), tol())
            .unwrap();
        assert_eq!(n.parameter, 0.0, "{a} {b}");
    }
}

#[test]
fn vertices_of_tilted_ellipses_are_found_through_the_rounding_of_the_placement() {
    for (a, b) in SHAPES {
        for scale in SCALES {
            let (a, b) = (a * scale, b * scale);
            for turn in 0..60 {
                let t = turn as f64 * 0.1;
                let placement = frame(
                    Point3::new(scale * t.cos(), -scale, scale * t.sin()),
                    Vector3::new(t.sin(), 0.3, 1.0),
                    Vector3::new(1.0, t.cos(), 0.2),
                );
                let e = Ellipse::new(placement, a, b, range(-1.0, 1.0), tol()).unwrap();
                let p = placement.origin() + placement.x_axis() * (1.5 * a);
                let n = e.nearest_point(p, tol()).unwrap();
                assert!(
                    (n.distance - 0.5 * a).abs() <= 1e-9 * a.max(1.0),
                    "{a} {b} {turn}: {}",
                    n.distance
                );
                assert!(n.parameter.abs() <= 1e-6, "{a} {b} {turn}: {}", n.parameter);
            }
        }
    }
}

#[test]
fn feet_reached_only_through_the_grid_cells_next_to_angle_zero() {
    for (a, b, x, y) in [(1000.0, 0.3, 987.0, 0.05), (100.0, 1.0, 99.0, 0.1)] {
        for side in [1.0, -1.0] {
            let domain = if side > 0.0 {
                range(-2.0, 0.0)
            } else {
                range(0.0, 2.0)
            };
            let e = Ellipse::new(world(), a, b, domain, tol()).unwrap();
            let p = Point3::new(x, side * y, 0.0);
            let n = e.nearest_point(p, tol()).unwrap();
            let sampled = sampled_distance(&e, p);
            assert!(
                (n.distance - sampled).abs() <= 1e-9,
                "{a} {b} {side}: {} vs {sampled}",
                n.distance
            );
        }
    }
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }

    fn pick<T: Copy>(&mut self, of: &[T]) -> T {
        of[(self.next() * of.len() as f64) as usize % of.len()]
    }
}

fn sampled_distance(e: &Ellipse, p: Point3) -> f64 {
    const SAMPLES: usize = 2000;
    let domain = e.domain();
    let distance = |u: f64| (e.evaluate(u).unwrap() - p).length();
    let step = domain.length() / SAMPLES as f64;
    let at = |i: usize| (domain.start() + i as f64 * step).min(domain.end());
    let values: Vec<f64> = (0..=SAMPLES).map(|i| distance(at(i))).collect();
    let mut best = distance(domain.start()).min(distance(domain.end()));
    for i in 0..=SAMPLES {
        let lowest = values[i.saturating_sub(1)].min(values[(i + 1).min(SAMPLES)]);
        if values[i] > lowest {
            continue;
        }
        let (mut lo, mut hi) = (at(i.saturating_sub(1)), at((i + 1).min(SAMPLES)));
        for _ in 0..80 {
            let third = (hi - lo) / 3.0;
            if distance(lo + third) < distance(hi - third) {
                hi -= third;
            } else {
                lo += third;
            }
        }
        best = best.min(values[i]).min(distance(0.5 * (lo + hi)));
    }
    best
}

#[test]
fn random_arcs_and_points_agree_with_sampling() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let mut answered = 0;
    for case in 0..3000 {
        let scale = random.pick(&SCALES);
        let (a, b) = random.pick(&SHAPES);
        let (a, b) = (a * scale, b * scale);
        let start = random.pick(&[-1.0, -0.3, FRAC_PI_2 - 0.4, PI - 2.0, TAU - 0.5, -PI]);
        let length = random.pick(&[0.6, 2.0, 4.0, TAU]);
        let start = start + random.between(-0.2, 0.2);
        let placement = if case % 2 == 0 {
            world()
        } else {
            let mut v = || random.between(-1.0, 1.0);
            let origin = Point3::new(v() * scale, v() * scale, v() * scale);
            let z = Vector3::new(v(), v(), 2.0);
            frame(origin, z, Vector3::new(2.0, v(), v()))
        };
        let e = Ellipse::new(placement, a, b, range(start, start + length), tol()).unwrap();
        let size = a.max(b);
        let mut coordinate = || {
            if random.next() < 0.3 {
                random.pick(&NOISE) * size
            } else {
                random.between(-2.0, 2.0) * size
            }
        };
        let (x, y) = (coordinate(), coordinate());
        let z = random.pick(&[0.0, 0.3 * size]);
        let p = placement.origin()
            + placement.x_axis() * x
            + placement.y_axis() * y
            + placement.z_axis() * z;
        match e.nearest_point(p, tol()) {
            Ok(n) => {
                answered += 1;
                let sampled = sampled_distance(&e, p);
                assert!(
                    (n.distance - sampled).abs() <= 1e-7 * size,
                    "case {case}: {a} {b} {start} {length} ({x}, {y}, {z}): {} vs {sampled}",
                    n.distance
                );
            }
            Err(error) => assert!(
                matches!(error, GeometryError::AmbiguousNearest { .. }),
                "case {case}: {error:?}"
            ),
        }
    }
    assert!(answered > 2000, "{answered}");
}
