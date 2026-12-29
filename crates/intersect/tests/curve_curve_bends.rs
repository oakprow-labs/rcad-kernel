//! Bends, corners and ends that take up less than the tolerance: whether two
//! curves cross there is decided by how they come and go, and depends on neither
//! how the bend is written nor how the other curve is.

use crate::curve_curve_splines::{graph, polyline, product_of};
use crate::curve_curve_support::{binary, can, circle, floor, solve};
use crate::curve_curve_tips::{cubic, left_of, straight};
use crate::curve_roots::{BINARY, JUST_UNDER, point};
use crate::fixtures::tol;
use crate::splines::{Random, Twin};
use geometry::{Curve, ParameterRange};
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{self, Tangent, Transversal};
use std::f64::consts::{PI, TAU};

/// The contact of the one point of two curves on the floor.
fn contact(a: &dyn Curve, b: &dyn Curve, what: &str) -> Contact {
    let result = solve(a, b, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{what}: {result:?}");
    assert_eq!(result.points().len(), 1, "{what}: {result:?}");
    result.points()[0].contact
}

/// A cubic with its corner at the origin from three control points there, up to
/// `apart` from it, over even or uneven knots. Its arms go to the left, `half`
/// radians up and down.
fn corner(random: &mut Random, half: f64, apart: f64) -> NurbsCurve {
    let (sin, cos) = half.sin_cos();
    let up = [1.0, 0.6, 0.3].map(|r| [-r * cos, r * sin, 0.0]);
    let tip = [0; 3].map(|_| [0; 2].map(|_| apart * random.between(-1.0, 1.0)));
    let down = [0.3, 0.6, 1.0].map(|r| [-r * cos, -r * sin, 0.0]);
    let points = [up, tip.map(|[x, y]| [x, y, 0.0]), down].concat();
    let even = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let uneven = [0.0, 0.0, 0.0, 0.0, 0.3, 0.9, 1.1, 2.0, 2.2, 3.1];
    let knots = random.pick(&[even, uneven]);
    cubic(&[&knots[..], &[knots[9]; 3]].concat(), &points)
}

/// In front of the tip, or through one arm: exact, apart by rounding, and by up to
/// 0.03 of the tolerance.
#[test]
fn a_corner_of_repeated_control_points_is_met_as_its_arms_lie() {
    let mut random = Random(390);
    let within = tol().linear();
    let mut seen = [0, 0];
    for wedge in [9.0, 60.0, 120.0f64] {
        for lean in [-1.1, -0.373, 0.6f64] {
            for apart in [0.0, 1e-14, 1e-11, 3e-7] {
                let share = random.between(0.4, 0.8);
                let (sin, cos) = lean.sin_cos();
                let at = |far: f64| [share * within / cos + far * sin, far * cos, 0.0];
                let (a, b) = (at(-0.8), at(0.8));
                let curve = corner(&mut random, 0.5 * wedge.to_radians(), apart);
                let points = curve.control_points().iter();
                let sides = points.map(|p| left_of(a, b, [p.x, p.y, 0.0]) > 0.0);
                let sides: Vec<bool> = sides.collect();
                // A spline gets no more often through a line than its control points do.
                let crossings = sides.windows(2).filter(|w| w[0] != w[1]).count();
                assert!(crossings < 2, "{wedge} {lean} {apart} {share}");
                for way in straight(a, b) {
                    let result = solve(&curve, &*way, &floor(), tol());
                    let what = format!("{wedge} {lean} {apart} {share} {:?}", way.domain());
                    let crossed = result.points().iter().filter(|p| p.contact == Transversal);
                    assert_eq!(crossed.count(), crossings, "{what}: {result:?}");
                    if crossings == 0 {
                        assert_eq!(result.points().len(), 1, "{what}: {result:?}");
                    }
                    seen[crossings] += 1;
                }
            }
        }
    }
    assert!(seen.iter().all(|&count| count > 40), "{seen:?}");
}

/// Four ways off to the rim, from bends that are all less than the tolerance from
/// the origin. The curves cross if their ends take turns around the rim.
fn tangled(random: &mut Random, angles: [f64; 2], within: f64, degree: usize) -> NurbsCurve {
    let far = |angle: f64, r: f64| [r * angle.cos(), r * angle.sin(), 0.0];
    let mut points: Vec<[f64; 3]> = [2.0, 1.5, 1.0].map(|r| far(angles[0], r)).to_vec();
    for i in 0..2 + random.below(3) {
        let last = points[points.len() - 1];
        points.push(if i > 0 && random.below(4) == 0 {
            last
        } else {
            [0; 3].map(|_| 0.45 * within * random.between(-1.0, 1.0))
        });
        let last = points.len() - 1;
        points[last][2] = 0.0;
    }
    points.extend([1.0, 1.5, 2.0].map(|r| far(angles[1], r)));
    let mut knots = vec![0.0; degree + 1];
    for _ in 0..points.len() - degree - 1 {
        knots.push(knots[knots.len() - 1] + random.between(0.3, 1.5));
    }
    knots.extend(vec![knots[knots.len() - 1] + 1.0; degree + 1]);
    let weights = points.iter().map(|_| random.between(0.4, 2.0)).collect();
    let points = points.iter().map(|&p| point(p)).collect();
    NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, weights).unwrap()
}

/// Whether two curves cross is decided by where they come from and go to, however
/// they bend on the way inside the tolerance.
#[test]
fn curves_that_bend_inside_the_tolerance_cross_as_their_ends_lie() {
    let mut random = Random(391);
    let within = binary().linear();
    let mut seen = [0, 0];
    for case in 0..45 {
        let start = random.between(0.0, TAU);
        // Ends a quarter radian or more apart, so that each arm leaves on its own.
        let mut ends = [0.0; 4];
        for i in 1..4 {
            ends[i] = ends[i - 1] + random.between(0.25, 1.7);
        }
        if ends[3] > TAU - 0.25 {
            continue;
        }
        let ends = ends.map(|angle| start + angle);
        let (one, two, crosses) = match random.below(3) {
            0 => ([ends[0], ends[2]], [ends[3], ends[1]], true),
            1 => ([ends[0], ends[1]], [ends[2], ends[3]], false),
            _ => ([ends[3], ends[0]], [ends[1], ends[2]], false),
        };
        let degree = 1 + random.below(3);
        let curve = tangled(&mut random, one, within, degree);
        let degree = 1 + random.below(3);
        let other = tangled(&mut random, two, within, degree);
        let result = solve(&curve, &other, &floor(), binary());
        let what = format!("case {case}, {crosses}: {result:?}");
        assert!(result.overlaps().is_empty(), "{what}");
        let odd = result.points().iter().filter(|p| p.contact == Transversal);
        assert_eq!(odd.clone().count() % 2, usize::from(crosses), "{what}");
        for crossing in odd {
            let across = other.evaluate(crossing.parameter_second).unwrap();
            assert!((across - crossing.point).length() < 1e-9, "{what}");
        }
        seen[usize::from(crosses)] += 1;
    }
    assert!(seen.iter().all(|&count| count > 9), "{seen:?}");
}

/// A V on a cylinder with its tip at the angle `turn` and height 0, or a bend
/// `near` wide and deep in place of the tip.
#[test]
fn a_tight_corner_on_a_cylinder_is_met_as_its_arms_lie() {
    // At a half turn an angle jumps.
    for turn in [0.0, 1.0, PI, -1.5, PI + 1e-5] {
        for near in [0.0, 0.05 * BINARY, 0.4 * BINARY] {
            let wound = |x: f64, z: f64| {
                let angle = turn + x / 8.0;
                [8.0 * angle.cos(), 8.0 * angle.sin(), z]
            };
            let arm = |side: f64| {
                (1..=30).map(move |i| {
                    let x = f64::from(i) / 20.0;
                    wound(side * (near + x), 2.0 * x)
                })
            };
            let mut points: Vec<[f64; 3]> = arm(-1.0).rev().collect();
            points.extend([wound(-near, 0.0), wound(0.0, -near), wound(near, 0.0)]);
            points.extend(arm(1.0));
            let curve = polyline(&points);
            for share in [0.1, 0.5, 0.97] {
                let what = format!("{turn} {near} {share}");
                let meets = |other: &dyn Curve, contact: Contact| {
                    let result = solve(&curve, other, &can(), binary());
                    assert_eq!(result.points().len(), 1, "{what}: {result:?}");
                    assert_eq!(result.points()[0].contact, contact, "{what}: {result:?}");
                };
                let below = -near - share * (BINARY - near);
                let ring = circle([0.0, 0.0, below], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
                meets(&ring, Tangent);
                meets(&Twin::circle(ring).spline, Tangent);
                // Beside the tip a ruling goes through one arm alone.
                for x in [-1.0, 1.0] {
                    let [a, b, _] = wound(x * share * BINARY, 0.0);
                    for way in straight([a, b, -3.0], [a, b, 3.0]) {
                        meets(&*way, Transversal);
                    }
                }
            }
        }
    }
}

/// The spline stops less than the tolerance from the line, and square to it: its last
/// control points are in one place, or make a leg far shorter than the tolerance
/// to any side.
#[test]
fn an_end_of_control_points_in_one_place_goes_on_as_the_curve_does() {
    let before = [[0.0, -3.0, 0.0], [0.3, -2.0, 0.0], [0.0, -1.0, 0.0]];
    for (short, legs_of) in [
        (0.5 * BINARY, &[0.0, 1e-13, 1e-9, 1e-7][..]),
        (0.9 * BINARY, &[0.0, 1e-13, 1e-9, 1e-7]),
        (JUST_UNDER, &[0.0, 1e-13]),
    ] {
        for &apart in legs_of {
            for (x, y) in [(0.0, 1.0), (1.0, 0.0), (-0.8, -0.6)] {
                for legs in 1..=3 {
                    let mut points = before.to_vec();
                    points.extend((0..=legs).map(|i| {
                        let along = apart * f64::from(i - legs);
                        [along * x, along * y - short, 0.0]
                    }));
                    let count = points.len();
                    let mut knots = vec![0.0; 4];
                    knots.extend((1..count - 3).map(|i| i as f64));
                    knots.extend([(count - 3) as f64; 4]);
                    let bent = cubic(&knots, &points);
                    for curve in [&bent, &polyline(&points)] {
                        for way in straight([-4.0, 0.0, 0.0], [5.0, 0.0, 0.0]) {
                            let what = format!("{short} {apart} {x} {y} {legs} {:?}", way.domain());
                            assert_eq!(contact(curve, &*way, &what), Transversal, "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// The way on from the end is along one arm of a corner, or half the tolerance
/// inside it, where it has gone through the other arm.
#[test]
fn an_end_in_line_with_an_arm_of_a_corner_touches_it() {
    let corner = polyline(&[[0.0, 4.0, 0.0], [0.0; 3], [4.0, 0.0, 0.0]]);
    for short in [0.0, 0.25 / 1024.0, 1.0 / 1024.0, 0.5, 0.9] {
        for (up, expected) in [
            (0.0, Tangent),
            (1e-13, Tangent),
            (-1e-13, Tangent),
            (-0.4 * BINARY, Tangent),
            (0.4 * BINARY, Transversal),
        ] {
            let end = [-short * BINARY, up, 0.0];
            for way in straight([-3.0, up, 0.0], end) {
                let what = format!("{short} {up} {:?}", way.domain());
                assert_eq!(contact(&corner, &*way, &what), expected, "{what}");
            }
        }
    }
}

/// Two arcs are off the plane to its two sides, and cross as seen from above. Where
/// they are that near the tolerance from each other they are so on a stretch that is
/// far shorter than it.
#[test]
fn bent_curves_off_the_plane_cross_strictly_under_the_tolerance() {
    let arc = |x: f64, height: f64| {
        let round = circle([x, 0.0, height], [1.0, 0.0, 0.0], 8.0, (0.2, 2.9));
        (Twin::circle(round).spline, round)
    };
    for share in [0.0, 0.9, 0.999, 0.99999] {
        let height = 0.5 * share * BINARY;
        let ((low, low_arc), (high, high_arc)) = (arc(-3.0, -height), arc(3.0, height));
        let expected = contact(&low_arc, &high_arc, "arcs");
        assert_eq!(expected, Transversal);
        for (a, b) in [(&low as &dyn Curve, &high as &dyn Curve), (&low, &high_arc)] {
            assert_eq!(contact(a, b, &format!("{share}")), expected, "{share}");
        }
    }
    for share in [1.0, 1.00001] {
        let height = 0.5 * share * BINARY;
        let ((low, _), (high, _)) = (arc(-3.0, -height), arc(3.0, height));
        assert!(solve(&low, &high, &floor(), binary()).is_empty(), "{share}");
    }
}

/// The curve bends over the line between two knots, further from the chord there than
/// from the line, and by the tolerance or more. So the chord does not get to the line,
/// though the curve goes through it twice.
#[test]
fn a_bend_crosses_a_line_that_its_chord_does_not_reach() {
    for (over, sag) in [(1.0, 1.02), (1.1, 1.3), (1.2, 1.45)] {
        let heights = product_of(-1.0, &[4.0, 4.0], 2);
        let heights: Vec<f64> = heights.iter().map(|y| y + over * BINARY).collect();
        let wide = (sag * BINARY).sqrt();
        let curve = graph(&heights).insert_knot(4.0 - wide, 1).unwrap();
        let curve = curve.insert_knot(4.0 + wide, 1).unwrap();
        let half = (over * BINARY).sqrt();
        let expected = [4.0 - half, 4.0 + half].map(|x| (x, x, Transversal));
        for way in straight([0.0; 3], [8.0, 0.0, 0.0]) {
            let result = solve(&curve, &*way, &floor(), binary());
            let what = format!("{over} {sag} {:?}: {result:?}", way.domain());
            assert_eq!(result.points().len(), 2, "{what}");
            for (point, (x, _, contact)) in result.points().iter().zip(expected) {
                assert!((point.parameter_first - x).abs() < 1e-9, "{what}");
                assert_eq!(point.contact, contact, "{what}");
            }
        }
    }
}

/// Each bends over its chord between two knots by 0.6 of the tolerance, towards the
/// other. The curves are `over` apart in the middle and cross twice, and the chords
/// do not.
#[test]
fn two_bends_cross_though_their_chords_do_not() {
    let wide = (0.6 * BINARY).sqrt();
    for over in [1.05, 1.1, 1.19] {
        let bent = |up: f64| {
            let heights = product_of(-up, &[4.0, 4.0], 2);
            let heights: Vec<f64> = heights
                .iter()
                .map(|y| y + 0.5 * up * over * BINARY)
                .collect();
            let curve = graph(&heights).insert_knot(4.0 - wide, 1).unwrap();
            curve.insert_knot(4.0 + wide, 1).unwrap()
        };
        let half = (0.5 * over * BINARY).sqrt();
        let result = solve(&bent(1.0), &bent(-1.0), &floor(), binary());
        assert_eq!(result.points().len(), 2, "{over}: {result:?}");
        for (point, x) in result.points().iter().zip([4.0 - half, 4.0 + half]) {
            assert!(
                (point.parameter_first - x).abs() < 1e-9,
                "{over}: {result:?}"
            );
            assert_eq!(point.contact, Transversal, "{over}: {result:?}");
        }
    }
}

/// After they cross, both turn away and come within the tolerance once more, less
/// than it from the crossing along each. All their corners there are near each other.
#[test]
fn a_crossing_and_a_touch_nearer_than_the_tolerance_are_one_point() {
    let of = |up: f64| {
        let points = [[-2e3, -1e3], [0.0; 2], [0.0, 0.75], [0.5, 0.3], [2e3, 1e3]];
        polyline(&points.map(|[x, y]| [x * BINARY, up * y * BINARY, 0.0]))
    };
    assert_eq!(contact(&of(1.0), &of(-1.0), "one"), Transversal);
}

/// Two circles reach a twentieth of the tolerance into each other, as seen from
/// above. As they are off the plane to its two sides they part between the places
/// where they cross.
#[test]
fn circles_off_the_plane_that_barely_overlap_cross_twice() {
    let deep = 0.05 * BINARY;
    let height = 0.5 * 0.9999 * BINARY;
    let half = (8.0 * deep).sqrt();
    for start in (0..20).map(|i| -2.0 - 0.013 * f64::from(i)) {
        let ring = |side: f64| {
            let centre = [side * (8.0 - 0.5 * deep), 0.0, side * height];
            circle(centre, [-side, 0.0, 0.0], 8.0, (start, 2.0))
        };
        let (low, high) = (ring(-1.0), ring(1.0));
        let splines = [low, high].map(|ring| Twin::circle(ring).spline);
        for (a, b) in [
            (&low as &dyn Curve, &high as &dyn Curve),
            (&splines[0], &high),
            (&splines[0], &splines[1]),
        ] {
            let result = solve(a, b, &floor(), binary());
            assert_eq!(result.points().len(), 2, "{start}: {result:?}");
            for point in result.points() {
                assert_eq!(point.contact, Transversal, "{start}: {result:?}");
                assert!((point.point.y.abs() - half).abs() < 0.1 * half);
            }
        }
    }
}

/// Polylines whose corners are at one place, or that go straight through it, along
/// eight directions: every side of one is exactly in line with a corner of the
/// other.
#[test]
fn arms_from_one_place_cross_if_they_take_turns() {
    let rim = [
        [4.0, 0.0, 0.0],
        [3.0, 3.0, 0.0],
        [0.0, 2.0, 0.0],
        [-3.0, 3.0, 0.0],
        [-5.0, 0.0, 0.0],
        [-2.0, -2.0, 0.0],
        [0.0, -4.0, 0.0],
        [1.0, -1.0, 0.0],
    ];
    let mut seen = [0, 0];
    for [a, b, c, d] in (0..8 * 8 * 8 * 8).map(|n| [n % 8, n / 8 % 8, n / 64 % 8, n / 512]) {
        if a > b || c > d || [a, b].iter().any(|i| [c, d].contains(i)) || a == b || c == d {
            continue;
        }
        let is_between = |i: usize| a < i && i < b;
        let crosses = is_between(c) != is_between(d);
        let by_way = |from: usize, to: usize| polyline(&[rim[from], [0.0; 3], rim[to]]);
        let straight = |from: usize, to: usize| polyline(&[rim[from], rim[to]]);
        let mut others = vec![by_way(c, d)];
        if d - c == 4 {
            others.push(straight(c, d));
        }
        for other in others {
            let what = format!("{a} {b} {c} {d}");
            let expected = if crosses { Transversal } else { Tangent };
            assert_eq!(contact(&by_way(a, b), &other, &what), expected, "{what}");
            seen[usize::from(crosses)] += 1;
        }
    }
    assert!(seen.iter().all(|&count| count > 100), "{seen:?}");
}

/// The bent curve goes over the straight one twice within one piece of both, and is
/// 1.1 of the tolerance above it the first time.
#[test]
fn a_crossing_too_far_off_the_plane_does_not_count_for_another() {
    let up = |share: f64| share * BINARY;
    let low = polyline(&[[0.0, 0.0, up(-0.9)], [4.0, 0.0, up(0.3)]]);
    let line = straight([0.0, 0.0, up(-0.9)], [4.0, 0.0, up(0.3)]).remove(0);
    // `(x - 1) (x - 3) / 50`.
    let points = [[0.0, 0.06], [2.0, -0.1], [4.0, 0.06]];
    let points = points.map(|[x, y]| point([x, y, up(0.5)])).to_vec();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 4.0, 4.0, 4.0]).unwrap();
    let bent = NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap();
    for other in [&low as &dyn Curve, &*line] {
        let result = solve(&bent, other, &floor(), binary());
        assert_eq!(result.points().len(), 1, "{result:?}");
        assert_eq!(result.points()[0].contact, Transversal, "{result:?}");
        assert!((result.points()[0].parameter_first - 3.0).abs() < 1e-9);
    }
}

/// End to end they part by 1.8 of the tolerance, most of it off the plane. As lines
/// they cross only if they part by a 1,024th of it to the side.
#[test]
fn segments_end_to_end_cross_as_lines_do_seen_from_above() {
    let past = BINARY / 1024.0;
    for (rise, expected) in [
        (0.0, Tangent),
        (0.999 * past, Tangent),
        (1.001 * past, Transversal),
        (20.0 * past, Transversal),
    ] {
        let off = 0.9 * BINARY;
        let (a, b, c) = ([0.0, 0.0, off], [10.0, 0.0, 0.0], [20.0, rise, off]);
        for (i, one) in straight(a, b).iter().enumerate() {
            for (j, two) in straight(b, c).iter().enumerate() {
                let what = format!("{rise} {i} {j}");
                assert_eq!(contact(&**one, &**two, &what), expected, "{what}");
            }
        }
    }
}

/// The way through is over legs that are far shorter than the tolerance and head
/// along it.
#[test]
fn an_end_goes_on_through_a_place_with_several_control_points() {
    for leg in [0.0, 1e-13, 1e-8] {
        let side = [
            [-4.0, 0.0, 0.0],
            [0.0; 3],
            [0.0, leg, 0.0],
            [0.0; 3],
            [4.0, 0.0, 0.0],
        ];
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        for curve in [polyline(&side), cubic(&knots, &side)] {
            for short in [0.5 * BINARY, 0.99 * BINARY] {
                for way in straight([0.0, 3.0, 0.0], [0.0, short, 0.0]) {
                    let what = format!("{leg} {short} {:?}", way.domain());
                    assert_eq!(contact(&curve, &*way, &what), Transversal, "{what}");
                }
            }
        }
    }
}

/// It gets half the tolerance through the line, and back to it with no way through
/// at its end.
#[test]
fn a_curve_that_crosses_and_ends_along_the_other_has_crossed() {
    let deep = 0.5 * BINARY;
    let points = [
        [-4.0, 3.0],
        [-2.0, 0.5 * (3.0 - deep)],
        [0.0, -deep],
        [2.0, 0.0],
        [4.0, 0.0],
    ];
    let points = points.map(|[x, y]| point([x, y, 0.0])).to_vec();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let curve = NurbsCurve::new(knots, points, vec![1.0; 5]).unwrap();
    for curve in [&curve, &curve.reversed().unwrap()] {
        for way in straight([-6.0, 0.0, 0.0], [6.0, 0.0, 0.0]) {
            let what = format!("{:?}", way.domain());
            assert_eq!(contact(curve, &*way, &what), Transversal, "{what}");
        }
    }
}

/// After they cross, both turn away and come within the tolerance once more, less
/// than it from the crossing along each: one point, and they have crossed.
#[test]
fn a_touch_beside_a_crossing_is_one_point_with_it() {
    let of = |up: f64| {
        let points = [[-2000.0, -1000.0], [0.0; 2], [0.0, 0.8], [0.6, 0.3]];
        let points = [&points[..], &[[2000.0, 1000.0]]].concat();
        let points = points
            .iter()
            .map(|[x, y]| [x * BINARY, up * y * BINARY, 0.0]);
        polyline(&points.collect::<Vec<_>>())
    };
    assert_eq!(contact(&of(1.0), &of(-1.0), "one"), Transversal);
}

#[test]
fn a_touch_at_the_seam_is_at_the_start_or_the_end() {
    let kite = polyline(&[
        [0.0; 3],
        [3.0, 2.0, 0.0],
        [6.0, 0.0, 0.0],
        [3.0, -2.0, 0.0],
        [0.0; 3],
    ]);
    for way in straight([0.0, -4.0, 0.0], [0.0, 4.0, 0.0]) {
        let result = solve(&kite, &*way, &floor(), binary());
        assert!(
            [0.0, 4.0].contains(&result.points()[0].parameter_first),
            "{result:?}"
        );
    }
}

/// A corner at the origin, both ways round, with its arms to the left at 30 degrees
/// from the axis.
fn tips() -> [NurbsCurve; 2] {
    let (sin, cos) = (PI / 6.0).sin_cos();
    let arm = |side: f64| [-4.0 * cos, 4.0 * side * sin, 0.0];
    [1.0, -1.0].map(|side| polyline(&[arm(side), [0.0; 3], arm(-side)]))
}

/// The one point of two curves, and how far apart they are there.
fn place(a: &dyn Curve, b: &dyn Curve) -> (Contact, f64) {
    let result = solve(a, b, &floor(), binary());
    assert_eq!(result.points().len(), 1, "{result:?}");
    let point = &result.points()[0];
    let gap = b.evaluate(point.parameter_second).unwrap() - point.point;
    (point.contact, gap.length())
}

/// In front of the tip a place can be past the way straight on from an arm. That is
/// on no other side of the corner, and not where the curves are furthest past each
/// other.
#[test]
fn a_touch_beside_a_tip_is_where_the_curves_are_nearest() {
    let near = 0.3 * BINARY;
    let mut ways = straight([near, -3.0, 0.0], [near, 3.0, 0.0]);
    ways.extend(straight([near, 3.0, 0.0], [near, -3.0, 0.0]));
    // From the front to a place square to the lower arm, and back to the front.
    let (sin, cos) = (PI / 6.0).sin_cos();
    let turn = [near * (sin - cos), -near * (sin + cos), 0.0];
    let front = |angle: f64| {
        let along = [BINARY * angle.cos(), BINARY * angle.sin(), 0.0];
        [0, 1, 2].map(|i| turn[i] + 4096.0 * (along[i] - turn[i]))
    };
    for [a, b] in [[-0.87, -0.96], [-0.96, -0.87]] {
        ways.push(Box::new(polyline(&[front(a), turn, front(b)])));
    }
    for tip in tips() {
        for way in &ways {
            let (contact, gap) = place(&tip, &**way);
            assert_eq!(contact, Tangent, "{:?}", way.domain());
            assert!((gap - near).abs() < 1e-9, "{:?} {gap}", way.domain());
        }
    }
}

/// The straight one goes through one arm, and then past the way straight on from the
/// other, which it does not cross.
#[test]
fn a_crossing_beside_a_tip_is_where_the_curves_meet() {
    let up = 0.3 * BINARY;
    for tip in tips() {
        for [a, b] in [[-3.0, 3.0], [3.0, -3.0]] {
            for way in straight([a, up, 0.0], [b, up, 0.0]) {
                let (contact, gap) = place(&tip, &*way);
                assert_eq!(contact, Transversal, "{a} {:?}", way.domain());
                assert!(gap < 1e-9, "{a} {:?} {gap}", way.domain());
            }
        }
    }
}

/// The corner of the first is inside a spur of the second, which goes there and back,
/// and the two cross once beside it.
#[test]
fn a_crossing_beside_a_spur_is_where_the_curves_meet() {
    let of = |points: &[[f64; 2]]| {
        let points = points.iter().map(|[x, y]| [x * BINARY, y * BINARY, 0.0]);
        polyline(&points.collect::<Vec<_>>())
    };
    let left = 0.1 - 0.4;
    let corner = of(&[
        [4000.0, 2000.0],
        [left, 0.05 - 0.4],
        [left, 0.05],
        [-4000.0, 0.0],
    ]);
    let spur = of(&[
        [1000.0, -4000.0],
        [-0.4, -0.4],
        [0.4, 0.0],
        [-0.4, -0.4],
        [1000.0, 4000.0],
    ]);
    let (contact, gap) = place(&corner, &spur);
    assert_eq!(contact, Transversal);
    assert!(gap < 1e-9, "{gap}");
}

/// The straight one is all within the tolerance of a zigzag whose legs go through it
/// three quarters of the tolerance apart, and get three times the tolerance away. It
/// crosses each leg if it goes on to where there are none, or if they are further
/// apart.
#[test]
fn a_curve_all_near_the_legs_of_another_touches_them() {
    for (share, last, expected) in [
        (0.75, 7.5, Tangent),
        (0.75, 10.0, Transversal),
        (3.0, 7.5, Transversal),
    ] {
        let step = share * BINARY;
        let corners = (0..=8).map(|i| {
            let up = if i % 2 == 0 { -3.0 } else { 3.0 };
            [step * f64::from(i), up * BINARY, 0.0]
        });
        let zigzag = polyline(&corners.collect::<Vec<_>>());
        for way in straight([0.5 * step, 0.0, 0.0], [last * step, 0.0, 0.0]) {
            let result = solve(&zigzag, &*way, &floor(), binary());
            let contacts: Vec<Contact> = result.points().iter().map(|p| p.contact).collect();
            assert_eq!(contacts, [expected; 8], "{share} {last} {:?}", way.domain());
            assert!(result.overlaps().is_empty(), "{share} {last}");
        }
    }
}

/// The bend is far tighter than the tolerance, and the straight one passes inside
/// it, nearer to one end: `share` of the tolerance from that, and further than the
/// tolerance from the other.
#[test]
fn a_short_bend_is_measured_from_its_nearer_end() {
    for (share, count) in [(0.99999, 1), (1.00001, 0)] {
        for up in [1.0, -1.0] {
            let (near, far) = (up * share * BINARY, up * 1.0015 * BINARY);
            let wide = 0.04 * BINARY;
            let top = up * 1.005 * BINARY;
            for ends in [[far, near], [near, far]] {
                let points = [[-wide, ends[0]], [0.0, top], [wide, ends[1]]];
                let points = points.map(|[x, y]| point([x, y, 0.0])).to_vec();
                for end in [1e-3, 1.0, 50.0] {
                    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, end, end, end]).unwrap();
                    let bend = NurbsCurve::new(knots, points.clone(), vec![1.0; 3]).unwrap();
                    for way in straight([-3.0, 0.0, 0.0], [3.0, 0.0, 0.0]) {
                        let result = solve(&bend, &*way, &floor(), binary());
                        let what = format!("{share} {up} {ends:?} {end} {:?}", way.domain());
                        assert_eq!(result.points().len(), count, "{what}: {result:?}");
                    }
                }
            }
        }
    }
}

/// The first turns back in a bend of a 500th of the tolerance, and both its arms run
/// along the second.
#[test]
fn both_arms_of_a_tight_bend_run_along_a_curve_beside_them() {
    let of = |points: [[f64; 2]; 4]| {
        let points = points.map(|[x, y]| [x * BINARY, y * BINARY, 0.0]);
        cubic(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &points)
    };
    let bent = of([[-0.94, -1.29], [1.35, 1.28], [1.22, 0.94], [0.19, -0.16]]);
    let beside = of([[0.45, 1.3], [0.75, -1.19], [0.08, -0.47], [-1.09, -1.01]]);
    // The least radius of the bend is at 0.5658. Where the second arm starts to count
    // is less exact than where the curves are nearest an end.
    let arms = [
        ([0.0, 0.520092], [0.0, 1.0]),
        ([0.55, 1.0], [0.0, 0.315449]),
    ];
    for (first_back, second_back) in [(false, false), (true, false), (false, true), (true, true)] {
        let turned = |curve: &NurbsCurve, back: bool| match back {
            true => curve.reversed().unwrap(),
            false => curve.clone(),
        };
        let (first, second) = (turned(&bent, first_back), turned(&beside, second_back));
        let result = solve(&first, &second, &floor(), binary());
        assert!(result.points().is_empty(), "{result:?}");
        assert_eq!(result.overlaps().len(), 2, "{result:?}");
        let ends = |range: ParameterRange, back: bool| match back {
            true => [1.0 - range.end(), 1.0 - range.start()],
            false => [range.start(), range.end()],
        };
        for (i, (along_first, along_second)) in arms.into_iter().enumerate() {
            let found = &result.overlaps()[if first_back { 1 - i } else { i }];
            let found_ends = [
                (ends(found.range_first, first_back), along_first, 0.01),
                (ends(found.range_second, second_back), along_second, 1e-5),
            ];
            for (found, expected, within) in found_ends {
                for (a, b) in found.into_iter().zip(expected) {
                    assert!((a - b).abs() < within, "{result:?}");
                }
            }
            let is_same_way = (i == 1) != (first_back != second_back);
            assert_eq!(found.same_direction, is_same_way, "{result:?}");
        }
    }
}
