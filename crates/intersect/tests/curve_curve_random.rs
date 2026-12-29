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
use rcad_intersect::{Contact, CurveCurveIntersection};
use std::f64::consts::{PI, TAU};

pub const SCALES: [f64; 4] = [0.01, 1.0, 100.0, 10_000.0];

/// A curve of a random kind, and its equation: zero on the whole line, circle
/// or ellipse, and of opposite signs beside it.
pub struct Drawn {
    pub curve: Box<dyn Curve>,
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

/// A frame up to 10 m from the origin along each axis, turned at random.
pub fn world(random: &mut Random) -> Frame {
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

pub fn out(frame: Frame, [u, v, w]: [f64; 3]) -> Point3 {
    frame.origin() + frame.x_axis() * u + frame.y_axis() * v + frame.z_axis() * w
}

/// A line, arc or elliptic arc on the plane of `on`, about `size` mm across.
pub fn flat(random: &mut Random, on: Frame, size: f64) -> Drawn {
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
pub fn wrapped(random: &mut Random, on: Frame, radius: f64) -> Drawn {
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
                && p.contact == Contact::Transversal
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
        let touches = |result: &CurveCurveIntersection| {
            let points = result.points().iter();
            points.filter(|p| p.contact == Contact::Tangent).count()
        };
        assert_eq!(
            touches(&before),
            touches(&moved),
            "case {case}: {before:?} {moved:?}"
        );
    }
    assert!(points > 100, "{points}");
}

/// How much of the angle from `start` for `length` the angle from `from` for
/// `span` covers, on a circle.
fn common(start: f64, length: f64, from: f64, span: f64) -> f64 {
    let from = start + (from - start).rem_euclid(TAU);
    let part = |from: f64| (start + length).min(from + span) - start.max(from);
    part(from).max(0.0) + part(from - TAU).max(0.0)
}

#[test]
fn random_arcs_of_one_circle_or_ellipse_share_what_both_cover() {
    let mut random = Random(1969);
    let mut stretches = 0;
    for case in 0..600 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let long = size * random.between(0.3, 1.0);
        let ellipse = random.below(2) == 0;
        let short = if ellipse { long * 0.6 } else { long };
        let (first, second) = (random.arc(), random.arc());
        // The second is written with its axes turned by quarters, and may run
        // the other way.
        let quarters = random.below(4);
        let turn = quarters as f64 * PI / 2.0;
        let up = random.pick(&[1.0, -1.0]);
        let x = [
            on.x_axis(),
            on.y_axis(),
            on.x_axis() * -1.0,
            on.y_axis() * -1.0,
        ][quarters];
        let turned = Frame::new(on.origin(), on.z_axis() * up, x, tol()).unwrap();
        let radii = if quarters.is_multiple_of(2) {
            (long, short)
        } else {
            (short, long)
        };
        let a = Ellipse::new(on, long, short, first, tol()).unwrap();
        let b = Ellipse::new(turned, radii.0, radii.1, second, tol()).unwrap();
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        let result = solve(&a, &b, &plane, tol());

        let from = if up > 0.0 {
            turn + second.start()
        } else {
            turn - second.end()
        };
        let expected = common(first.start(), first.length(), from, second.length());
        let found: f64 = result
            .overlaps()
            .iter()
            .map(|o| o.range_first.length())
            .sum();
        assert!(
            (found - expected).abs() < 1e-6,
            "case {case}: {found} for {expected}: {result:?}"
        );
        for o in result.overlaps() {
            stretches += 1;
            assert_eq!(o.same_direction, up > 0.0, "case {case}: {result:?}");
            let at = if up > 0.0 {
                o.range_second.start()
            } else {
                o.range_second.end()
            };
            let off = (turn + up * at - o.range_first.start()).rem_euclid(TAU);
            assert!(off.min(TAU - off) < 1e-6, "case {case}: {result:?}");
        }
        assert!(result.points().is_empty(), "case {case}: {result:?}");
    }
    assert!(stretches > 500, "{stretches}");
}

#[test]
fn random_segments_of_one_line_share_what_both_cover() {
    let mut random = Random(2036);
    let (mut stretches, mut empty) = (0, 0);
    for case in 0..600 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let heading = random.between(0.0, TAU);
        let (sin, cos) = heading.sin_cos();
        let direction = on.x_axis() * cos + on.y_axis() * sin;
        let at = |s: f64| on.origin() + direction * (s * size);
        let mut ends = || {
            let from = random.between(-2.0, 1.0);
            (from, from + random.between(0.1, 2.0))
        };
        let (a, b) = (ends(), ends());
        let reverse = random.below(2) == 0;
        let first = Line::between(at(a.0), at(a.1), tol()).unwrap();
        let (from, to) = if reverse { (b.1, b.0) } else { (b.0, b.1) };
        let second = Line::between(at(from), at(to), tol()).unwrap();
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        let result = solve(&first, &second, &plane, tol());

        let (low, high) = (a.0.max(b.0), a.1.min(b.1));
        assert!(result.points().is_empty(), "case {case}: {result:?}");
        if high <= low {
            empty += 1;
            assert!(result.is_empty(), "case {case}: {result:?}");
            continue;
        }
        stretches += 1;
        let [o] = result.overlaps() else {
            panic!("case {case}: {result:?}");
        };
        let close = |x: f64, y: f64| (x - y).abs() < 1e-7 * size.max(1.0);
        assert!(
            close(o.range_first.start(), (low - a.0) * size),
            "{case}: {o:?}"
        );
        assert!(
            close(o.range_first.end(), (high - a.0) * size),
            "{case}: {o:?}"
        );
        assert_eq!(o.same_direction, !reverse, "{case}: {o:?}");
    }
    assert!(stretches > 200 && empty > 50, "{stretches} {empty}");
}

/// A segment that runs at `heading` in the plane of `on` and is off it at its
/// ends by less than the tolerance. The place of the plane where it is at
/// `meeting` of its length, inside or outside it, is the origin of `on`.
struct Slanted {
    length: f64,
    meeting: f64,
    heading: (f64, f64),
    /// How far off the plane it is at its start and end.
    ends: [f64; 2],
}

impl Slanted {
    fn draw(random: &mut Random, heading: f64) -> Self {
        let off = tol().linear() * random.pick(&[0.3, 0.97]);
        let inside = random.below(3) > 0;
        Self {
            length: random.pick(&[1.0, 100.0, 5000.0]) * random.between(0.3, 1.0),
            meeting: if inside {
                random.between(0.1, 0.9)
            } else {
                random.pick(&[-0.5, 1.4]) + random.between(-0.3, 0.3)
            },
            heading: heading.sin_cos(),
            ends: [0; 2].map(|_| random.between(-off, off)),
        }
    }

    /// The point at `share` of its length, in the coordinates of the plane.
    fn at(&self, share: f64) -> [f64; 3] {
        let along = (share - self.meeting) * self.length;
        let (sin, cos) = self.heading;
        let height = self.ends[0] + (self.ends[1] - self.ends[0]) * share;
        [along * cos, along * sin, height]
    }

    fn line(&self, on: Frame) -> Line {
        Line::between(out(on, self.at(0.0)), out(on, self.at(1.0)), tol()).unwrap()
    }

    /// The greater distance of the two ends of `other` from the line of this.
    fn furthest(&self, other: &Self) -> f64 {
        let vector = |[x, y, z]: [f64; 3]| Vector3::new(x, y, z);
        let (from, to) = (vector(self.at(0.0)), vector(self.at(1.0)));
        let along = to - from;
        let gap = |p: [f64; 3]| (vector(p) - from).cross(along).length() / along.length();
        gap(other.at(0.0)).max(gap(other.at(1.0)))
    }

    fn reaches(&self) -> bool {
        (0.0..=1.0).contains(&self.meeting)
    }
}

/// The segments cross where they do from above, if both reach that place and
/// are under the tolerance apart there, and only come near anywhere else.
#[test]
fn random_segments_off_the_plane_cross_only_where_they_do_from_above() {
    let mut random = Random(3636);
    let tolerance = tol().linear();
    let near_it = |gap: f64| (gap - tolerance).abs() < 0.02 * tolerance;
    let mut judged = [0, 0];
    for case in 0..4000 {
        let on = world(&mut random);
        let heading = random.between(0.0, TAU);
        let first = Slanted::draw(&mut random, heading);
        // From a crossing that leaves the tolerance at once to one that keeps
        // within a tenth of it.
        let most = random.pick(&[1.0, 5.0]);
        let part = tolerance * 10f64.powf(random.between(-1.0, most));
        let angle = (part / first.length).min(1.5) * random.pick(&[1.0, -1.0]);
        let second = Slanted::draw(&mut random, heading + angle);
        let apart = (first.at(first.meeting)[2] - second.at(second.meeting)[2]).abs();
        let along = first.furthest(&second).min(second.furthest(&first));
        // A short segment may part from the other, from above, by so little that
        // rounding decides where they cross.
        let parts = angle.abs() * first.length.min(second.length);
        if near_it(apart) || near_it(along) || parts < 1e-7 {
            continue;
        }
        let crosses = first.reaches() && second.reaches() && apart < tolerance && along > tolerance;
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        let result = solve(&first.line(on), &second.line(on), &plane, tol());
        let what = format!("case {case}: {result:?}");
        if !result.overlaps().is_empty() {
            assert!(result.points().is_empty(), "{what}");
            continue;
        }
        let expected = if crosses {
            Contact::Transversal
        } else {
            Contact::Tangent
        };
        assert!(result.points().len() <= 1, "{what}");
        assert!(!crosses || result.points().len() == 1, "{what}");
        assert!(
            result.points().iter().all(|p| p.contact == expected),
            "{what}"
        );
        judged[usize::from(crosses)] += result.points().len();
    }
    assert!(judged.iter().all(|&count| count > 80), "{judged:?}");
}

/// The least of `f` between `low` and `high`, where it has one dip.
fn dip(f: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    for _ in 0..80 {
        let third = (high - low) / 3.0;
        if f(low + third) < f(high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    0.5 * (low + high)
}

/// The distance from `p` to `curve`, by sampling and then closing in.
fn distance(curve: &dyn Curve, p: Point3) -> f64 {
    let d = curve.domain();
    let count = 256;
    let at = |i: i32| (d.start() + d.length() * f64::from(i) / f64::from(count)).min(d.end());
    let gap = |t: f64| (curve.evaluate(t).unwrap() - p).length();
    let best = (0..=count)
        .min_by(|&i, &j| gap(at(i)).total_cmp(&gap(at(j))))
        .unwrap();
    gap(dip(gap, at((best - 1).max(0)), at((best + 1).min(count))))
}

/// A circle or ellipse, and a line or circle that comes to `by` mm short of
/// touching it at a random place, or `-by` mm past touching it.
pub fn nearly_touching(
    random: &mut Random,
    on: Frame,
    size: f64,
    by: f64,
    whole: bool,
) -> (Box<dyn Curve>, Box<dyn Curve>) {
    let long = random.between(0.3, 1.0) * size;
    let short = long * random.pick(&[1.0, 0.7]);
    let mut domain = || {
        if whole {
            ParameterRange::FULL_TURN
        } else {
            random.arc()
        }
    };
    let (first, second) = (domain(), domain());
    let base: Box<dyn Curve> = if short == long {
        Box::new(Circle::new(on, long, first, tol()).unwrap())
    } else {
        Box::new(Ellipse::new(on, long, short, first, tol()).unwrap())
    };
    let u = random.between(0.0, TAU);
    let (sin, cos) = u.sin_cos();
    let at = out(on, [long * cos, short * sin, 0.0]);
    let outward = on.x_axis() * (short * cos) + on.y_axis() * (long * sin);
    let normal = outward.normalized().unwrap();
    let along = on.z_axis().cross(normal);
    let other: Box<dyn Curve> = if random.below(2) == 0 {
        let from = at + normal * by;
        let reach = random.between(0.1, 1.0) * size;
        let start = from + along * -reach;
        let end = from + along * (random.between(0.1, 1.0) * size);
        Box::new(Line::between(start, end, tol()).unwrap())
    } else {
        let radius = random.between(0.3, 1.0) * size;
        let centre = at + normal * (radius + by);
        let frame = Frame::new(centre, on.z_axis(), normal * -1.0, tol()).unwrap();
        let domain = if whole {
            second
        } else {
            let half = random.between(0.3, 3.0);
            range(-half, random.between(0.3, 3.0))
        };
        Box::new(Circle::new(frame, radius, domain, tol()).unwrap())
    };
    (base, other)
}

/// The places on `a`, by their parameters, where its distance from `b` has a
/// dip, with the distance there.
fn dips(a: &dyn Curve, b: &dyn Curve) -> Vec<(f64, f64)> {
    let d = a.domain();
    let count = 400;
    let at = |i: usize| (d.start() + d.length() * i as f64 / count as f64).min(d.end());
    let gap = |t: f64| distance(b, a.evaluate(t).unwrap());
    let gaps: Vec<f64> = (0..=count).map(|i| gap(at(i))).collect();
    (0..=count)
        .filter(|&i| gaps[i] <= gaps[i.saturating_sub(1)] && gaps[i] <= gaps[(i + 1).min(count)])
        .map(|i| {
            let t = dip(gap, at(i.saturating_sub(1)), at((i + 1).min(count)));
            (t, gap(t))
        })
        .collect()
}

#[test]
fn curves_that_nearly_touch_meet_where_sampling_comes_within_the_tolerance() {
    let mut random = Random(4242);
    let tolerance = tol().linear();
    let (mut near, mut apart) = (0, 0);
    for case in 0..300 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let by = random.between(-3.0, 3.0) * tolerance;
        let (a, b) = nearly_touching(&mut random, on, size, by, false);
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        let result = solve(&*a, &*b, &plane, tol());
        for (t, gap) in dips(&*a, &*b) {
            if gap > 0.5 * tolerance {
                continue;
            }
            near += 1;
            // Reported: on a stretch, or a point that the curve gets to from
            // here without leaving the tolerance.
            let stretched = result
                .overlaps()
                .iter()
                .any(|o| (o.range_first.start() - 1e-6..=o.range_first.end() + 1e-6).contains(&t));
            let pointed = result.points().iter().any(|p| {
                let d = a.domain();
                let closed = d.length() > TAU - 1e-9;
                let turns = if closed {
                    vec![-TAU, 0.0, TAU]
                } else {
                    vec![0.0]
                };
                turns.iter().any(|turn| {
                    let s = p.parameter_first + turn;
                    (0..=40).all(|i| {
                        let u = t + (s - t) * f64::from(i) / 40.0;
                        let u = if closed {
                            d.start() + (u - d.start()).rem_euclid(TAU)
                        } else {
                            u
                        };
                        let u = u.clamp(d.start(), d.end());
                        distance(&*b, a.evaluate(u).unwrap()) < 1.01 * tolerance
                    })
                })
            });
            assert!(
                stretched || pointed,
                "case {case}, size {size}, by {by}: {t} at {gap}: {result:?}"
            );
        }
        if result.is_empty() {
            apart += 1;
        }
    }
    assert!(near > 100 && apart > 30, "{near} {apart}");
}

#[test]
fn whole_curves_touch_once_under_the_tolerance_and_cross_twice_past_it() {
    let mut random = Random(99);
    let tolerance = tol().linear();
    for case in 0..1500 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let (by, expected, contact) = match random.below(3) {
            0 => (random.between(-0.9, 0.9), 1, Some(Contact::Tangent)),
            1 => (random.between(2.0, 9.0), 0, None),
            _ => (random.between(-9.0, -2.0), 2, Some(Contact::Transversal)),
        };
        // Outside the other: a circle beside a circle or ellipse, or a line.
        let (a, b) = nearly_touching(&mut random, on, size, by * tolerance, true);
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        let result = solve(&*a, &*b, &plane, tol());
        let what = format!("case {case}, size {size}, by {by}: {result:?}");
        assert!(result.overlaps().is_empty(), "{what}");
        let points = result.points();
        let lines = points.len() == expected;
        // A line that ends before the second crossing has one.
        let short = expected == 2 && points.len() < 2;
        assert!(lines || short, "{what}");
        assert!(points.iter().all(|p| Some(p.contact) == contact), "{what}");
    }
}
