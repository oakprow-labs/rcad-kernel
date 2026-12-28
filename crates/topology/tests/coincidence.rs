//! The cost of the coincidence check, and that it gives the same answer as
//! the check it replaced, kept below as `old_fault`.

use crate::growth::{SIZES, assert_quadratic};
use geometry::{Frame, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, Entity, Fault, IdSource, ValidationError};
use std::collections::HashMap;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// A body with a lone vertex in a shell of its own at each point.
fn scatter(points: &[Point3]) -> Body {
    let t = Tolerance::default();
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t).unwrap();
    let side = ParameterRange::new(-1.0, 1.0).unwrap();
    let plane = Arc::new(Plane::new(frame, side, side, t).unwrap());
    let mut body = Body::new(IdSource::new());
    for &point in points {
        body.make_vertex_face_shell(point, plane.clone()).unwrap();
    }
    body
}

/// The grid of the check before this one: every pair `(a, b)`, `a < b`, in
/// the same or neighbouring cells `2 * linear` wide.
fn old_candidate_pairs(points: &[Point3], linear: f64) -> Vec<(usize, usize)> {
    let width = 2.0 * linear;
    let index = |c: f64| {
        let q = (c / width).floor();
        if q == 0.0 { 0.0 } else { q }
    };
    let cell = |p: Point3| [index(p.x), index(p.y), index(p.z)];
    let key = |c: [f64; 3]| c.map(f64::to_bits);
    let mut grid: HashMap<[u64; 3], Vec<usize>> = HashMap::new();
    for (i, &p) in points.iter().enumerate() {
        grid.entry(key(cell(p))).or_default().push(i);
    }
    let mut pairs = Vec::new();
    let mut seen = Vec::with_capacity(27);
    for (a, &p) in points.iter().enumerate() {
        let centre = cell(p);
        seen.clear();
        for dx in [-1.0, 0.0, 1.0] {
            for dy in [-1.0, 0.0, 1.0] {
                for dz in [-1.0, 0.0, 1.0] {
                    let near = key([centre[0] + dx, centre[1] + dy, centre[2] + dz]);
                    if seen.contains(&near) {
                        continue;
                    }
                    seen.push(near);
                    for &b in grid.get(&near).into_iter().flatten() {
                        if b > a {
                            pairs.push((a, b));
                        }
                    }
                }
            }
        }
    }
    pairs
}

/// The check before this one, on the body's vertices in storage order: the
/// first vertex whose coincident neighbours are not all coincident with each
/// other.
fn old_fault(body: &Body, tolerance: Tolerance) -> Result<(), ValidationError> {
    let (handles, points): (Vec<_>, Vec<_>) = body
        .vertices()
        .iter()
        .map(|(h, v)| (h, v.position()))
        .unzip();
    let coincident = |a: usize, b: usize| points[a].coincides_with(points[b], tolerance);
    let mut neighbours = vec![Vec::new(); points.len()];
    for (a, b) in old_candidate_pairs(&points, tolerance.linear()) {
        if coincident(a, b) {
            neighbours[a].push(b);
            neighbours[b].push(a);
        }
    }
    for (middle, near) in neighbours.iter().enumerate() {
        for (i, &a) in near.iter().enumerate() {
            if !near[i + 1..].iter().all(|&b| coincident(a, b)) {
                let fault = Fault::CoincidenceNotTransitive;
                let entity = Entity::Vertex(handles[middle]);
                return Err(ValidationError { fault, entity });
            }
        }
    }
    Ok(())
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    /// Uniform in [0, 1).
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn below(&mut self, n: usize) -> usize {
        usize::try_from(self.next() % n as u64).unwrap()
    }

    fn sign(&mut self) -> f64 {
        if self.next() & 1 == 0 { 1.0 } else { -1.0 }
    }

    /// `10^e` for `e` uniform in `[low, high]`, as a float.
    fn magnitude(&mut self, low: f64, high: f64) -> f64 {
        10f64.powf(low + (high - low) * self.unit())
    }

    fn direction(&mut self) -> Vector3 {
        match self.below(4) {
            0 => Vector3::new(1.0, 0.0, 0.0),
            1 => Vector3::new(0.0, -1.0, 0.0),
            2 => Vector3::new(0.0, 0.0, 1.0),
            _ => Vector3::new(self.unit() - 0.5, self.unit() - 0.5, self.unit() - 0.5),
        }
    }
}

/// A tolerance from subnormal to near the largest float.
fn tolerance(random: &mut Random) -> Tolerance {
    let linear = match random.below(8) {
        0 => f64::from_bits(1 + random.next() % 64),
        1 => f64::MAX / 2.0f64.powi(i32::try_from(random.below(4)).unwrap()),
        2 => 1e-5,
        3 => 0.5,
        _ => random.magnitude(-320.0, 307.0),
    };
    Tolerance::new(linear, 1e-11).unwrap()
}

/// Some points around `centre`, a few tolerances across, in one of several
/// shapes: chains just under and over the tolerance apart, tight clusters,
/// copies of earlier points (with `-0.0` for `0.0`), and points exactly the
/// tolerance apart along an axis.
fn points(random: &mut Random, centre: Point3, linear: f64) -> Vec<Point3> {
    let mut points: Vec<Point3> = Vec::new();
    let count = 1 + random.below(24);
    let finite = |p: Point3| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
    while points.len() < count {
        let shape = random.below(6);
        let step = linear * (0.3 + 0.9 * random.unit());
        let along = random.direction();
        let start = if points.is_empty() || random.below(2) == 0 {
            centre
        } else {
            points[random.below(points.len())]
        };
        let new: Vec<Point3> = match shape {
            // A chain: often coincident with the next, not the one after.
            0 => (0..2 + random.below(5))
                .map(|i| start + along * (step * i as f64))
                .collect(),
            // A cluster well inside the tolerance.
            1 => (0..2 + random.below(8))
                .map(|_| {
                    let r = linear * 0.45 * random.unit();
                    start + random.direction() * r
                })
                .collect(),
            // A copy of an earlier point, or `-0.0` for its zeros.
            2 if !points.is_empty() => {
                let p = points[random.below(points.len())];
                let flip = |c: f64| if c == 0.0 { -c } else { c };
                vec![if random.below(2) == 0 {
                    p
                } else {
                    Point3::new(flip(p.x), flip(p.y), flip(p.z))
                }]
            }
            // Exactly the tolerance apart, or the floats either side.
            3 => {
                let d = match random.below(3) {
                    0 => linear,
                    1 => linear.next_down(),
                    _ => linear.next_up(),
                };
                vec![start, Point3::new(start.x + d, start.y, start.z)]
            }
            // Anywhere nearby.
            _ => vec![
                centre
                    + Vector3::new(
                        random.sign() * random.unit(),
                        random.sign() * random.unit(),
                        random.sign() * random.unit(),
                    ) * (3.0 * linear),
            ],
        };
        points.extend(new.into_iter().filter(|&p| finite(p)));
    }
    points.truncate(count);
    for _ in 0..random.below(3) {
        let i = random.below(points.len());
        points.insert(random.below(points.len() + 1), points[i]);
    }
    points
}

fn centre(random: &mut Random, linear: f64) -> Point3 {
    let scale = match random.below(4) {
        0 => 0.0,
        1 => linear * 10.0 * random.unit(),
        _ => random.magnitude(-320.0, 300.0),
    };
    let mut c = || {
        let v = random.sign() * scale * random.unit();
        if v.is_finite() { v } else { 0.0 }
    };
    Point3::new(c(), c(), c())
}

// The new check must name the same vertex as the old one, or find nothing
// where it found nothing, on every body of a seeded corpus.
#[test]
fn agrees_with_the_old_check() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let cases = if cfg!(debug_assertions) {
        3_000
    } else {
        30_000
    };
    let mut faults = 0;
    for case in 0..cases {
        let t = tolerance(&mut random);
        let c = centre(&mut random, t.linear());
        let points = points(&mut random, c, t.linear());
        let body = scatter(&points);
        let expected = old_fault(&body, t);
        faults += usize::from(expected.is_err());
        assert_eq!(
            body.validate_structure(t),
            expected,
            "case {case}: {t:?} {points:?}"
        );
    }
    // Enough of each answer to mean something.
    assert!(faults > cases / 10 && faults < cases * 9 / 10, "{faults}");
}

// Larger bodies, some of whose chains run through big clusters.
#[test]
fn agrees_with_the_old_check_on_large_bodies() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    let cases = if cfg!(debug_assertions) { 30 } else { 300 };
    for case in 0..cases {
        let t = Tolerance::default();
        let linear = t.linear();
        let mut points = Vec::new();
        for _ in 0..20 {
            let c = centre(&mut random, linear);
            points.extend(self::points(&mut random, c, linear));
            points.extend(self::points(
                &mut random,
                Point3::new(0.0, 0.0, 0.0),
                linear,
            ));
        }
        let body = scatter(&points);
        assert_eq!(
            body.validate_structure(t),
            old_fault(&body, t),
            "case {case}"
        );
    }
}

fn time_to_validate(points: &[Point3]) -> Duration {
    let body = scatter(points);
    let start = Instant::now();
    assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
    start.elapsed()
}

// Many vertices at one point used to cost the cube of their number: 4000 took
// minutes. The bound is generous, for slow and debug builds; at the old cost
// it would take hours.
#[test]
fn many_vertices_at_one_point_validate_quickly() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let elapsed = time_to_validate(&vec![origin; 4_000]);
    assert!(elapsed < Duration::from_secs(1), "{elapsed:?}");
    let elapsed = time_to_validate(&vec![origin; 16_000]);
    assert!(elapsed < Duration::from_secs(5), "{elapsed:?}");
}

// Distinct vertices all within the tolerance of each other cost the square of
// their number, not the cube.
#[test]
fn a_cluster_of_distinct_vertices_validates_in_quadratic_time() {
    let mut random = Random(7);
    let mut cluster = |n: usize| -> Vec<Point3> {
        (0..n)
            .map(|_| {
                let mut c = || (random.unit() - 0.5) * 0.5e-5;
                Point3::new(c(), c(), c())
            })
            .collect()
    };
    let [small, large] = SIZES.map(&mut cluster);
    assert_quadratic(|| time_to_validate(&small), || time_to_validate(&large));
}
