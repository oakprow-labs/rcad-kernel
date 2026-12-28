//! Curves built to touch, up to the rounding of their own numbers: wherever
//! they are, and wherever their ends and seams are, they touch and do not
//! cross. Rounding alone puts such a pair a few units in the last place apart
//! or past each other.

use crate::curve_curve_random::world;
use crate::curve_curve_support::{binary, can, circle, cut, floor, round, segment, solve};
use crate::curve_roots::BINARY;
use crate::fixtures::{range, tol};
use crate::splines::Random;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point3, RigidTransform,
    Surface, Vector3,
};
use rcad_intersect::Contact::{self, Tangent, Transversal};
use std::f64::consts::{PI, TAU};

const SIZES: [f64; 5] = [0.1, 1.0, 100.0, 1000.0, 10_000.0];

/// How far a curve runs to either side of a touch, in radians, or in sizes for
/// a segment: on past it, from it, to it, or all the way round.
const PAST: (f64, f64) = (-0.5, 0.6);
const FROM: (f64, f64) = (0.0, 0.5);
const TO: (f64, f64) = (-0.7, 0.0);
const ROUND: (f64, f64) = (-1.0, TAU - 1.0);

/// The curves have one point, at `at`, and touch there.
fn touch(first: &dyn Curve, second: &dyn Curve, on: &dyn Surface, at: Point3, size: f64) {
    let result = solve(first, second, on, tol());
    let what = format!("size {size} at {at:?}: {result:?}");
    assert!(result.overlaps().is_empty(), "{what}");
    assert_eq!(result.points().len(), 1, "{what}");
    let found = &result.points()[0];
    assert!((found.point - at).length() < 0.01 * size, "{what}");
    assert_eq!(found.contact, Tangent, "{what}");
}

/// The two as given, and moved to three other places.
fn touch_wherever(
    random: &mut Random,
    [first, second]: [&dyn Curve; 2],
    on: &dyn Surface,
    at: Point3,
    size: f64,
) {
    touch(first, second, on, at, size);
    for _ in 0..3 {
        let by = RigidTransform::new(world(random));
        let [a, b] = [first, second].map(|curve| curve.moved(&by).unwrap());
        let on = on.moved(&by).unwrap();
        touch(&*a, &*b, &*on, by.apply_point(at).unwrap(), size);
    }
}

#[test]
fn whole_circles_whose_radii_are_whole_numbers_touch() {
    let directions = [
        (1.0, 0.0, 1.0),
        (0.0, -1.0, 1.0),
        (3.0, 4.0, 5.0),
        (3.0, -4.0, 5.0),
        (-4.0, 3.0, 5.0),
        (5.0, 12.0, 13.0),
        (-15.0, 8.0, 17.0),
    ];
    for (x, y, length) in directions {
        for (first, second) in (1..=12).flat_map(|i| (1..=12).map(move |j| (i, j))) {
            let (first, second) = (f64::from(first), f64::from(second));
            let at = Point3::new(first * x / length, first * y / length, 0.0);
            let beside = |apart: f64| round(apart * x / length, apart * y / length, second);
            let (a, floor) = (round(0.0, 0.0, first), floor());
            touch(&a, &beside(first + second), &floor, at, 1.0);
            if first != second {
                touch(&a, &beside(first - second), &floor, at, 1.0);
            }
        }
    }
}

/// A curve of the plane of `on` that goes through `at`, where it is square to
/// the unit vector `inward` and bends towards it. It runs `along` to either
/// side of there.
fn drawn(
    random: &mut Random,
    on: Frame,
    (at, inward): (Point3, Vector3),
    size: f64,
    along: (f64, f64),
) -> Box<dyn Curve> {
    let ahead = inward.cross(on.z_axis());
    let long = size * random.between(0.3, 1.0);
    let short = match random.below(3) {
        0 => {
            let [from, to] = [along.0, along.1.min(1.0)].map(|s| at + ahead * (s * size));
            return Box::new(Line::between(from, to, tol()).unwrap());
        }
        1 => long,
        _ => long * random.between(0.4, 0.95),
    };
    // In the ellipse's own axes the inward direction at `angle` is
    // `-(short cos, long sin)`.
    let angle = random.between(-PI, PI);
    let (sin, cos) = angle.sin_cos();
    let (n, m) = (short * cos, long * sin);
    let (n, m) = (n / n.hypot(m), m / n.hypot(m));
    let x_axis = inward * -n - ahead * m;
    let y_axis = on.z_axis().cross(x_axis);
    let centre = at - x_axis * (long * cos) - y_axis * (short * sin);
    let frame = Frame::new(centre, on.z_axis(), x_axis, tol()).unwrap();
    // The same arc a few turns on.
    let start = angle + random.pick(&[0.0, 20.0]) * TAU;
    let domain = range(start + along.0, start + along.1);
    if short == long {
        Box::new(Circle::new(frame, long, domain, tol()).unwrap())
    } else {
        Box::new(Ellipse::new(frame, long, short, domain, tol()).unwrap())
    }
}

fn is_line(curve: &dyn Curve) -> bool {
    curve.as_any().is::<Line>()
}

fn is_ellipse(curve: &dyn Curve) -> bool {
    curve.as_any().is::<Ellipse>()
}

#[test]
fn curves_of_a_plane_that_touch_do_so_wherever_they_are_and_end() {
    let mut random = Random(3610);
    let mut judged = 0;
    for _ in 0..700 {
        let on = world(&mut random);
        let size = random.pick(&SIZES);
        let (sin, cos) = random.between(0.0, TAU).sin_cos();
        let inward = on.x_axis() * cos + on.y_axis() * sin;
        let at = on.origin() + inward * (random.between(-1.0, 1.0) * size);
        let along = [0; 2].map(|_| random.pick(&[PAST, FROM, TO, ROUND]));
        // Bending the same way, the second is small enough to stay inside, and
        // still large enough to leave the tolerance.
        let inside = size >= 100.0 && random.below(2) == 0;
        let (second, reach) = if inside { (1.0, 0.015) } else { (-1.0, 1.0) };
        let a = drawn(&mut random, on, (at, inward), size, along[0]);
        let b = drawn(
            &mut random,
            on,
            (at, inward * second),
            size * reach,
            along[1],
        );
        if is_line(&*a) && is_line(&*b) || is_ellipse(&*a) && is_ellipse(&*b) {
            continue;
        }
        judged += 1;
        let wide = range(-10.0, 10.0);
        let plane = Plane::new(on, wide, wide, tol()).unwrap();
        // The whole of a small curve is near the touch.
        let within = size * reach;
        touch_wherever(&mut random, [&*a, &*b], &plane, at, within);
    }
    assert!(judged > 400, "{judged}");
}

/// Two sections of a cylinder whose heights differ by a multiple of
/// `1 - cos` of the angle from the touch.
#[test]
fn sections_of_a_cylinder_that_touch_do_so_wherever_they_are_and_end() {
    let mut random = Random(3611);
    for _ in 0..100 {
        let on = world(&mut random);
        let size = random.pick(&SIZES);
        let angle = random.between(0.0, TAU);
        let (sin, cos) = angle.sin_cos();
        let steep = random.pick(&[0.0, 2.0]);
        let lean = [0; 2].map(|_| random.between(-1.0, 1.0) * steep);
        let apart = random.between(0.1, 1.0);
        let along = [0; 2].map(|_| random.pick(&[PAST, FROM, TO, ROUND]));
        // The points at height `height + x lean.0 + y lean.1`, in sizes.
        let section = |height: f64, [x, y]: [f64; 2], along: (f64, f64)| {
            let slope = x.hypot(y);
            let turn = y.atan2(x);
            let ahead = on.x_axis() * turn.cos() + on.y_axis() * turn.sin();
            let frame = Frame::new(
                on.origin() + on.z_axis() * (height * size),
                on.z_axis() - ahead * slope,
                ahead + on.z_axis() * slope,
                tol(),
            );
            let domain = range(angle - turn + along.0, angle - turn + along.1);
            let long = size * slope.hypot(1.0);
            Ellipse::new(frame.unwrap(), long, size, domain, tol()).unwrap()
        };
        let a = section(0.0, lean, along[0]);
        let other = [lean[0] - apart * cos, lean[1] - apart * sin];
        let b = section(apart, other, along[1]);
        let height = range(-10.0 * size, 10.0 * size);
        let can = Cylinder::new(on, size, ParameterRange::FULL_TURN, height, tol()).unwrap();
        let radial = on.x_axis() * cos + on.y_axis() * sin;
        let up = lean[0] * cos + lean[1] * sin;
        let at = on.origin() + (radial + on.z_axis() * up) * size;
        touch_wherever(&mut random, [&a, &b], &can, at, size);
    }
}

/// What a curve is to get past another to cross it: a 1,024th of the tolerance.
const LEAST: f64 = BINARY / 1024.0;

/// Shares of it that are too little, and that are enough.
const DEPTHS: [(f64, Contact); 6] = [
    (0.0, Tangent),
    (0.5, Tangent),
    (0.99, Tangent),
    (1.0, Transversal),
    (1.01, Transversal),
    (4.0, Transversal),
];

fn one_point(first: &dyn Curve, second: &dyn Curve, on: &dyn Surface, contact: Contact) {
    let result = solve(first, second, on, binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert_eq!(result.points()[0].contact, contact, "{result:?}");
}

/// The segment runs that far inside the top of the circle, and ends halfway
/// between its two crossings, so that it has one of them.
#[test]
fn a_segment_barely_inside_a_circle_only_touches_it() {
    for (share, contact) in DEPTHS {
        let up = 8.0 - share * LEAST;
        let half = segment([8.0, up, 0.0], [0.0, up, 0.0]);
        one_point(&half, &round(0.0, 0.0, 8.0), &floor(), contact);
    }
}

/// The section rises to height 8 at angle 0, where it ends, and the circle is
/// that far below.
#[test]
fn a_section_barely_past_a_circle_only_touches_it() {
    let whole = cut(4.0, 0.5);
    let (long, short) = (whole.x_radius(), whole.y_radius());
    let half = Ellipse::new(*whole.frame(), long, short, range(0.0, 1.0), tol()).unwrap();
    // The heights are not exact, so not at the very share.
    for (share, contact) in DEPTHS.into_iter().filter(|(share, _)| *share != 1.0) {
        let height = 8.0 - share * LEAST;
        let ring = circle([0.0, 0.0, height], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
        one_point(&half, &ring, &can(), contact);
    }
}

/// The rising segment is that far to one side of the falling one at its start
/// and to the other at its end, and passes it in height on the way.
#[test]
fn segments_that_part_barely_from_above_do_not_cross() {
    let up = 0.9 * BINARY;
    for (share, contact) in DEPTHS.into_iter().filter(|(share, _)| *share != 1.0) {
        let aside = share * LEAST;
        let falling = segment([-50.0, 0.0, up], [50.0, 0.0, -up]);
        let rising = segment([-50.0, -aside, -up], [50.0, aside, up]);
        one_point(&falling, &rising, &floor(), contact);
    }
}

/// As above, with a short segment across a long one. At its ends the short one
/// is that far to the side of the long one, which gets much further from the
/// line of the short one. Which of the two is followed goes by their domains.
#[test]
fn a_short_segment_that_parts_barely_from_a_long_one_does_not_cross_it() {
    let long = segment([-50.0, 0.0, 0.5 * BINARY], [50.0, 0.0, 0.5 * BINARY]);
    for (share, contact) in DEPTHS.into_iter().filter(|(share, _)| *share != 1.0) {
        let end = Vector3::new(0.5, share * LEAST, 0.9 * BINARY);
        for start in [0.0, 5.0] {
            let half = end.length();
            let origin = Point3::new(0.0, 0.0, 0.0) - end * ((half + start) / half);
            let domain = range(start, start + 2.0 * half);
            let short = Line::new(origin, end, domain, tol()).unwrap();
            one_point(&long, &short, &floor(), contact);
        }
    }
}
