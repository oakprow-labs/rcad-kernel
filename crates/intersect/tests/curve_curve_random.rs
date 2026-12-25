//! Random pairs against sampling, and curves built through a chosen point, at
//! scales from 0.01 mm to 10 m and up to 10 m from the origin.
//!
//! A curve is described here in the coordinates of its surface, with its own
//! equation, and the crossings are found by following one curve and looking for
//! changes of sign of the other's equation. None of it is shared with the
//! solution.

use crate::curve_curve_support::solve;
use crate::fixtures::{range, tol};
use crate::splines::Random;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point3, RigidTransform,
    Surface, Vector3,
};
use intersect::CurveCurveIntersection;
use std::f64::consts::{PI, TAU};

const SCALES: [f64; 4] = [0.01, 1.0, 100.0, 10_000.0];

/// A curve of a random kind, and its equation: zero on the whole line, circle
/// or ellipse, and of opposite signs beside it.
struct Drawn {
    curve: Box<dyn Curve>,
    height: Box<dyn Fn(Point3) -> f64>,
    /// The parameter of a point of the whole curve, if the curve has it.
    at: Box<dyn Fn(Point3) -> Option<f64>>,
    ellipse: bool,
}

/// The angle in `domain` that is `angle` but for whole turns, away from its
/// ends.
fn inside(angle: f64, domain: ParameterRange) -> Option<f64> {
    let shifted = domain.start() + (angle - domain.start()).rem_euclid(TAU);
    let margin = 1e-3;
    let closed = domain.length() > TAU - margin;
    (closed || (shifted > domain.start() + margin && shifted < domain.end() - margin))
        .then_some(shifted)
}

fn world(random: &mut Random) -> Frame {
    let origin = [0; 3].map(|_| random.between(-10_000.0, 10_000.0));
    let [x, y, z] = origin;
    let (z_axis, x_axis) = (random.direction(), random.direction());
    let vector = |v: [f64; 3]| Vector3::new(v[0], v[1], v[2]);
    match Frame::new(Point3::new(x, y, z), vector(z_axis), vector(x_axis), tol()) {
        Ok(frame) => frame,
        Err(_) => world(random),
    }
}

fn local(frame: Frame) -> impl Fn(Point3) -> [f64; 3] + Copy {
    move |p| {
        let d = p - frame.origin();
        [frame.x_axis(), frame.y_axis(), frame.z_axis()].map(|axis| d.dot(axis))
    }
}

fn out(frame: Frame, [u, v, w]: [f64; 3]) -> Point3 {
    frame.origin() + frame.x_axis() * u + frame.y_axis() * v + frame.z_axis() * w
}

/// A line, arc or elliptic arc on the plane of `on`, about `size` mm across.
fn flat(random: &mut Random, on: Frame, size: f64) -> Drawn {
    let centre = [0; 2].map(|_| random.between(-0.5, 0.5) * size);
    let turn = random.between(0.0, TAU);
    let into = local(on);
    let (sin, cos) = turn.sin_cos();
    // The coordinates of a point about the centre, along the curve's axes.
    let own = move |p: Point3| {
        let [u, v, _] = into(p);
        let (u, v) = (u - centre[0], v - centre[1]);
        [u * cos + v * sin, v * cos - u * sin]
    };
    let middle = out(on, [centre[0], centre[1], 0.0]);
    let x_axis = on.x_axis() * cos + on.y_axis() * sin;
    let up = random.pick(&[1.0, -1.0]);
    let frame = Frame::new(middle, on.z_axis() * up, x_axis, tol()).unwrap();
    let radius = random.between(0.2, 1.0) * size;
    match random.below(3) {
        0 => {
            let (from, to) = (-size, random.between(0.2, 1.0) * size);
            let line = Line::between(middle + x_axis * from, middle + x_axis * to, tol()).unwrap();
            let length = to - from;
            Drawn {
                curve: Box::new(line),
                height: Box::new(move |p| own(p)[1]),
                at: Box::new(move |p| {
                    let s = own(p)[0] - from;
                    (s > 1e-6 * size && s < length - 1e-6 * size).then_some(s)
                }),
                ellipse: false,
            }
        }
        kind => {
            let domain = random.arc();
            let squashed = if kind == 1 {
                radius
            } else {
                radius * random.between(0.2, 0.9)
            };
            let curve: Box<dyn Curve> = if kind == 1 {
                Box::new(Circle::new(frame, radius, domain, tol()).unwrap())
            } else {
                Box::new(Ellipse::new(frame, radius, squashed, domain, tol()).unwrap())
            };
            Drawn {
                curve,
                height: Box::new(move |p| {
                    let [x, y] = own(p);
                    ((x / radius).hypot(y / squashed) - 1.0) * squashed
                }),
                at: Box::new(move |p| {
                    let [x, y] = own(p);
                    inside((up * y / squashed).atan2(x / radius), domain)
                }),
                ellipse: kind == 2,
            }
        }
    }
}

/// A ruling, a circle or an ellipse on the cylinder of `radius` about the z
/// axis of `on`.
fn wrapped(random: &mut Random, on: Frame, radius: f64) -> Drawn {
    let into = local(on);
    let angle_of = move |p: Point3| {
        let [u, v, _] = into(p);
        v.atan2(u)
    };
    let turn = random.between(-PI, PI);
    if random.below(3) == 0 {
        let (sin, cos) = turn.sin_cos();
        let from = random.between(-2.0, 0.0) * radius;
        let to = random.between(0.2, 2.0) * radius;
        let at = |w: f64| out(on, [radius * cos, radius * sin, w]);
        let line = Line::between(at(from), at(to), tol()).unwrap();
        return Drawn {
            curve: Box::new(line),
            height: Box::new(move |p| {
                let from_ruling = (angle_of(p) - turn + PI).rem_euclid(TAU) - PI;
                from_ruling * radius
            }),
            at: Box::new(move |p| {
                let s = into(p)[2] - from;
                (s > 1e-6 * radius && s < to - from - 1e-6 * radius).then_some(s)
            }),
            ellipse: false,
        };
    }
    let height = random.between(-0.5, 0.5) * radius;
    let slope = random.pick(&[0.0, 1.0]) * random.between(0.1, 1.5);
    let up = random.pick(&[1.0, -1.0]);
    let domain = random.arc();
    let (sin, cos) = turn.sin_cos();
    let middle = out(on, [0.0, 0.0, height]);
    let normal = on.z_axis() - (on.x_axis() * cos + on.y_axis() * sin) * slope;
    let long = on.x_axis() * cos + on.y_axis() * sin + on.z_axis() * slope;
    let frame = Frame::new(middle, normal * up, long, tol()).unwrap();
    let curve: Box<dyn Curve> = if slope == 0.0 {
        Box::new(Circle::new(frame, radius, domain, tol()).unwrap())
    } else {
        let major = radius * slope.hypot(1.0);
        Box::new(Ellipse::new(frame, major, radius, domain, tol()).unwrap())
    };
    Drawn {
        curve,
        height: Box::new(move |p| {
            let w = into(p)[2];
            w - height - slope * radius * (angle_of(p) - turn).cos()
        }),
        at: Box::new(move |p| inside(up * (angle_of(p) - turn), domain)),
        ellipse: slope != 0.0,
    }
}

/// The parameters on both curves where `a` crosses `b`, by sampling `a` and
/// bisecting each change of sign; `None` if the two come close without
/// crossing, which sampling cannot judge.
fn sampled(a: &Drawn, b: &Drawn, size: f64) -> Option<Vec<(f64, f64)>> {
    let domain = a.curve.domain();
    let count = 4000;
    let at = |i: usize| domain.start() + domain.length() * i as f64 / count as f64;
    let height = |t: f64| (b.height)(a.curve.evaluate(t.min(domain.end())).unwrap());
    let heights: Vec<f64> = (0..=count).map(|i| height(at(i))).collect();
    let mut found = Vec::new();
    for i in 0..count {
        let (before, after) = (heights[i], heights[i + 1]);
        let near = before.abs() < 0.01 * size;
        let turns_back = i > 0
            && near
            && (before - heights[i - 1]) * (after - before) <= 0.0
            && (heights[i - 1] > 0.0) == (after > 0.0);
        if turns_back {
            return None;
        }
        // A change of sign that is a jump of the angle is not a crossing.
        if (before > 0.0) == (after > 0.0) || (before - after).abs() > size {
            continue;
        }
        let (mut low, mut high) = (at(i), at(i + 1));
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            if (height(middle) > 0.0) == (before > 0.0) {
                low = middle;
            } else {
                high = middle;
            }
        }
        if let Some(s) = (b.at)(a.curve.evaluate(low).unwrap()) {
            found.push((low, s));
        }
    }
    Some(found)
}

fn has(result: &CurveCurveIntersection, a: f64, b: f64, angle: bool) -> bool {
    let same = |x: f64, y: f64| {
        let d = (x - y).abs();
        d < 1e-4 || (angle && (d - TAU).abs() < 1e-4)
    };
    let points = result.points();
    points
        .iter()
        .any(|p| same(p.parameter_first, a) && same(p.parameter_second, b))
}

/// Whether an end of one curve is near the other whole curve, where the
/// tolerance, not the sign, says whether they meet.
fn ends_near(a: &Drawn, b: &Drawn, size: f64) -> bool {
    let domain = a.curve.domain();
    [domain.start(), domain.end()]
        .iter()
        .any(|&t| (b.height)(a.curve.evaluate(t).unwrap()).abs() < 1e-3 * size)
}

fn compare(
    pairs: usize,
    seed: u64,
    draw: impl Fn(&mut Random) -> (Drawn, Drawn, Box<dyn Surface>, f64),
) {
    let mut random = Random(seed);
    let (mut judged, mut crossings) = (0, 0);
    for case in 0..pairs {
        let (a, b, surface, size) = draw(&mut random);
        if a.ellipse && b.ellipse && surface.as_any().is::<Plane>() {
            continue;
        }
        let result = solve(&*a.curve, &*b.curve, &*surface, tol());
        let (Some(expected), false) = (sampled(&a, &b, size), ends_near(&a, &b, size)) else {
            continue;
        };
        if ends_near(&b, &a, size) {
            continue;
        }
        judged += 1;
        crossings += expected.len();
        assert_eq!(
            result.points().len(),
            expected.len(),
            "case {case}: {result:?} {expected:?}"
        );
        assert!(result.overlaps().is_empty(), "case {case}: {result:?}");
        let angle = true;
        for (s, t) in expected {
            assert!(
                has(&result, s, t, angle),
                "case {case}: {result:?} lacks ({s}, {t})"
            );
        }
    }
    assert!(
        judged > pairs / 2 && crossings > pairs / 4,
        "{judged} {crossings}"
    );
}

#[test]
fn random_pairs_on_a_plane_cross_where_sampling_says() {
    compare(1500, 36, |random| {
        let on = world(random);
        let size = random.pick(&SCALES);
        let a = flat(random, on, size);
        let b = flat(random, on, size);
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        (a, b, Box::new(plane), size)
    });
}

#[test]
fn random_pairs_on_a_cylinder_cross_where_sampling_says() {
    compare(1500, 63, |random| {
        let on = world(random);
        let size = random.pick(&SCALES);
        let a = wrapped(random, on, size);
        let b = wrapped(random, on, size);
        let height = range(-10.0 * size, 10.0 * size);
        let can = Cylinder::new(on, size, ParameterRange::FULL_TURN, height, tol()).unwrap();
        (a, b, Box::new(can), size)
    });
}

/// A line, circle or ellipse of the plane of `on` that runs through `point` at
/// `parameter`, heading along `heading` there.
fn through(
    random: &mut Random,
    on: Frame,
    point: [f64; 2],
    heading: f64,
    size: f64,
    ellipse: bool,
) -> (Box<dyn Curve>, f64) {
    let (sin, cos) = heading.sin_cos();
    let direction = on.x_axis() * cos + on.y_axis() * sin;
    let at = out(on, [point[0], point[1], 0.0]);
    let parameter = random.between(0.3, 5.9);
    if random.below(2) == 0 {
        let start = at + direction * (-parameter * size);
        let end = at + direction * size;
        let line = Line::between(start, end, tol()).unwrap();
        return (Box::new(line), parameter * size);
    }
    let long = random.between(0.3, 1.0) * size;
    let short = if ellipse {
        long * random.between(0.3, 0.9)
    } else {
        long
    };
    let (s, c) = parameter.sin_cos();
    // The tangent at `parameter`, in the ellipse's own axes, and how far the
    // axes are turned to point it along `heading`.
    let (dx, dy) = (-long * s, short * c);
    let turned = heading - dy.atan2(dx);
    let (sin, cos) = turned.sin_cos();
    let x_axis = on.x_axis() * cos + on.y_axis() * sin;
    let y_axis = on.z_axis().cross(x_axis);
    let centre = at - x_axis * (long * c) - y_axis * (short * s);
    let frame = Frame::new(centre, on.z_axis(), x_axis, tol()).unwrap();
    let whole = ParameterRange::FULL_TURN;
    let curve: Box<dyn Curve> = if ellipse {
        Box::new(Ellipse::new(frame, long, short, whole, tol()).unwrap())
    } else {
        Box::new(Circle::new(frame, long, whole, tol()).unwrap())
    };
    (curve, parameter)
}

#[test]
fn curves_built_through_a_point_cross_there() {
    let mut random = Random(5036);
    for case in 0..1500 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let point = [0; 2].map(|_| random.between(-1.0, 1.0) * size);
        let heading = random.between(0.0, TAU);
        let apart = random.between(0.2, PI - 0.2);
        let ellipse = random.below(2) == 0;
        let (a, s) = through(&mut random, on, point, heading, size, ellipse);
        let (b, t) = through(&mut random, on, point, heading + apart, size, false);
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        let result = solve(&*a, &*b, &plane, tol());
        let found = result.points().iter().any(|p| {
            (p.parameter_first - s).abs() < 1e-6 * size.max(1.0)
                && (p.parameter_second - t).abs() < 1e-6 * size.max(1.0)
                && p.contact == intersect::Contact::Transversal
        });
        assert!(
            found,
            "case {case}, size {size}: {result:?} lacks ({s}, {t})"
        );
    }
}

#[test]
fn moving_the_curves_and_the_surface_moves_the_result() {
    let mut random = Random(77);
    let mut points = 0;
    for case in 0..600 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let (a, b) = (
            wrapped(&mut random, on, size),
            wrapped(&mut random, on, size),
        );
        let height = range(-10.0 * size, 10.0 * size);
        let can = Cylinder::new(on, size, ParameterRange::FULL_TURN, height, tol()).unwrap();
        let by = RigidTransform::new(world(&mut random));
        let before = solve(&*a.curve, &*b.curve, &can, tol());
        let moved = solve(
            &*a.curve.moved(&by).unwrap(),
            &*b.curve.moved(&by).unwrap(),
            &*can.moved(&by).unwrap(),
            tol(),
        );
        points += before.points().len();
        assert_eq!(before.points().len(), moved.points().len(), "case {case}");
        assert_eq!(
            before.overlaps().len(),
            moved.overlaps().len(),
            "case {case}"
        );
        for p in before.points() {
            assert!(
                has(&moved, p.parameter_first, p.parameter_second, true),
                "case {case}: {before:?} {moved:?}"
            );
        }
    }
    assert!(points > 100, "{points}");
}
