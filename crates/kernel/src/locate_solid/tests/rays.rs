//! The rays: the list of directions, which rays are dropped, and that one which
//! is not dropped is never wrong.

use super::bodies::{self, inside_out, point_in, shifted, together, world};
use super::*;
use geometry::{Circle, Ellipse};
use nurbs::{KnotVector, NurbsCurve};

fn vector([x, y, z]: [f64; 3]) -> Vector3 {
    Vector3::new(x, y, z)
}

fn degrees_between(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b)).to_degrees()
}

// --- the list ----------------------------------------------------------------

#[test]
fn no_direction_is_near_one_that_a_model_is_likely_to_use() {
    let whole = || (-3..=3).map(f64::from);
    let simple: Vec<_> = whole()
        .flat_map(|x| whole().flat_map(move |y| whole().map(move |z| Vector3::new(x, y, z))))
        .filter(|v| v.length() > 0.0)
        .collect();
    for direction in DIRECTIONS.map(vector) {
        for &other in &simple {
            let angle = degrees_between(direction, other);
            assert!(angle > 4.0, "{direction:?} is {angle} from {other:?}");
        }
        // Nor near a plane that two axes, or an axis and a diagonal, span.
        for normal in simple.iter().filter(|v| v.dot(**v) <= 2.0) {
            let angle = 90.0 - degrees_between(direction, *normal);
            assert!(angle.abs() > 4.0, "{direction:?} is {angle} off {normal:?}");
        }
    }
}

#[test]
fn the_directions_are_spread_over_the_whole_sphere() {
    for (i, a) in DIRECTIONS.iter().enumerate() {
        for b in &DIRECTIONS[i + 1..] {
            let angle = degrees_between(vector(*a), vector(*b));
            assert!((35.0..=171.0).contains(&angle), "{a:?} and {b:?}: {angle}");
        }
    }
    // A point just off an edge or a wall has at least half a sphere to go.
    let mut rng = Rng::new(3);
    for _ in 0..20_000 {
        let way = any_direction(&mut rng);
        let ahead = DIRECTIONS.iter().filter(|d| vector(**d).dot(way) > 0.0);
        assert!(ahead.count() >= 9, "{way:?}");
    }
}

// --- rays that are blocked ---------------------------------------------------

/// What can be put on a ray, 20 mm along it, so that it is dropped.
#[derive(Debug, Clone, Copy)]
enum Block {
    /// The corner of a cube.
    Vertex,
    /// The middle of an edge of a cube, with the rest of the cube beside it.
    Edge,
    /// The side of a cylinder, that the ray grazes.
    Tangent,
    /// A face of a cube, that the ray runs along.
    Face,
}

fn blocked(direction: Vector3, by: Block) -> Body {
    let along = direction.normalized().unwrap();
    let hint = Vector3::new(1.0, 0.0, 0.0);
    let at = p(0.0, 0.0, 0.0) + along * 20.0;
    // With the ray along its x axis.
    let square = Frame::new(at, along.cross(hint), along, tolerance()).unwrap();
    // With the ray at the same angle to all three axes.
    let turn =
        |x: f64, y: f64, z: f64| square.x_axis() * x + square.y_axis() * y + square.z_axis() * z;
    let root = 2.0_f64.sqrt();
    let corner = Frame::new(at, turn(1.0, 1.0, root), turn(1.0, 1.0, -root), tolerance()).unwrap();
    let cube = |frame: &Frame| block([1.0; 3], frame, tolerance()).unwrap().body;
    match by {
        Block::Vertex => cube(&corner),
        Block::Edge => cube(&shifted(&corner, [-0.5, 0.0, 0.0])),
        Block::Tangent => {
            // The axis is square to the ray and a radius from it.
            let upright = shifted(&square, [0.0, 0.5, -0.5]);
            cylinder(0.5, 1.0, &upright, tolerance()).unwrap().body
        }
        Block::Face => cube(&shifted(&square, [0.0, -0.5, 0.0])),
    }
}

/// The origin in a cube with a void in it, or in the cube, with blocks on some
/// of the rays: outside or inside.
fn surrounded(blocks: Vec<Body>, in_a_void: bool) -> Body {
    let cube = |half: f64| {
        let at = shifted(&world(), [-half; 3]);
        block([2.0 * half; 3], &at, tolerance()).unwrap().body
    };
    let mut bodies = vec![cube(50.0)];
    if in_a_void {
        bodies.push(inside_out(cube(30.0)));
        bodies.extend(blocks);
    } else {
        bodies.extend(blocks.into_iter().map(inside_out));
    }
    together(&bodies)
}

#[test]
fn each_ray_blocked_in_turn_leaves_the_answer_to_the_next() {
    let origin = p(0.0, 0.0, 0.0);
    for by in [Block::Vertex, Block::Edge, Block::Tangent, Block::Face] {
        for in_a_void in [true, false] {
            let expected = if in_a_void {
                PointInSolid::Outside
            } else {
                PointInSolid::Inside
            };
            for count in 0..=DIRECTIONS.len() {
                let ahead = &DIRECTIONS[..count];
                let blocks = ahead.iter().map(|&d| blocked(vector(d), by)).collect();
                let body = surrounded(blocks, in_a_void);
                let solid = Solid::new(&body, tolerance()).unwrap();
                for (i, &direction) in DIRECTIONS.iter().enumerate() {
                    let cast = solid.cast(origin, vector(direction)).unwrap();
                    let expected = (i >= count).then_some(expected);
                    assert_eq!(cast, expected, "{by:?}, ray {i} of {count}");
                }
                let found = locate_in_solid(&body, origin, tolerance());
                if count < DIRECTIONS.len() {
                    assert_eq!(found, Ok(expected), "{by:?}, {count}");
                } else {
                    assert_eq!(found, Err(PointInSolidError::BudgetExceeded));
                }
            }
        }
    }
}

#[test]
fn the_last_ray_answers_when_every_other_is_blocked() {
    for free in 0..DIRECTIONS.len() {
        let others = (0..DIRECTIONS.len()).filter(|&i| i != free);
        let blocks = others.map(|i| blocked(vector(DIRECTIONS[i]), Block::Vertex));
        let body = surrounded(blocks.collect(), true);
        assert_eq!(place(&body, p(0.0, 0.0, 0.0)), PointInSolid::Outside);
    }
}

/// A ray along x that passes an upright edge of a cube at a distance.
#[test]
fn a_ray_is_dropped_within_the_tolerance_of_an_edge_and_not_just_over_it() {
    let body = cube();
    let solid = Solid::new(&body, tolerance()).unwrap();
    let along = Vector3::new(1.0, 1e-3, 1e-3);
    for (past, dropped) in [
        (0.0, true),
        (0.99, true),
        (1.01, false),
        (-0.99, true),
        (-1.01, false),
        (-2.0, false),
    ] {
        // The edge is that along z at x = 0 and y = 0, met 20 mm on.
        let aim = p(0.0, past * T * along.length(), 4.0);
        let cast = solid.cast(aim - along * 20.0, along).unwrap();
        let expected = (!dropped).then_some(PointInSolid::Outside);
        assert_eq!(cast, expected, "{past} tolerances past the edge");
    }
}

#[test]
fn a_ray_is_dropped_within_a_wider_tolerance_that_an_edge_stores() {
    let mut body = cube();
    let upright = |edge: &Edge| {
        let bounds = edge.curve().bounding_box().unwrap();
        bounds.min() == p(0.0, 0.0, 0.0) && bounds.max() == p(0.0, 0.0, 8.0)
    };
    let edge = body.edges().iter().find(|(_, e)| upright(e)).unwrap().0;
    body.set_edge_tolerance(edge, Some(8.0 * T)).unwrap();
    let solid = Solid::new(&body, tolerance()).unwrap();
    let along = Vector3::new(1.0, 1e-3, 1e-3);
    for (past, dropped) in [(7.9, true), (8.1, false)] {
        let aim = p(0.0, past * T * along.length(), 4.0);
        let cast = solid.cast(aim - along * 20.0, along).unwrap();
        assert_eq!(cast.is_none(), dropped, "{past}");
    }
}

/// The nearest a ray comes to the side of a cylinder: just inside it, two
/// crossings within the tolerance are one touch.
#[test]
fn a_ray_is_dropped_within_the_tolerance_of_a_tangent_and_not_just_over_it() {
    let round = cylinder(4.0, 8.0, &world(), tolerance()).unwrap().body;
    let solid = Solid::new(&round, tolerance()).unwrap();
    let along = Vector3::new(1.0, 0.0, 1e-3);
    for (depth, dropped) in [
        (-1.01, false),
        (-0.99, true),
        (0.0, true),
        (0.99, true),
        (1.01, false),
    ] {
        let start = p(-20.0, 4.0 - depth * T, 4.0);
        let cast = solid.cast(start, along).unwrap();
        let expected = (!dropped).then_some(PointInSolid::Outside);
        assert_eq!(cast, expected, "{depth} tolerances deep");
    }
}

// --- a ray that is not dropped is right --------------------------------------

/// Aims rays from anywhere at places near edges, vertices and the sides of
/// round faces, to within a few tolerances.
#[test]
fn a_ray_aimed_near_an_edge_or_a_tangent_is_dropped_or_right() {
    let mut rng = Rng::new(270);
    let (mut dropped, mut right) = (0, 0);
    let frame = Placements::new(8, 40.0, Tolerance::new(1e-9, 1e-11).unwrap())
        .unwrap()
        .general();
    for known in bodies::all(&frame) {
        let solid = Solid::new(&known.body, tolerance()).unwrap();
        let curves: Vec<_> = known.body.edges().iter().map(|(_, e)| e.curve()).collect();
        for _ in 0..600 {
            let pick = usize::try_from(rng.below(curves.len() as u64)).unwrap();
            let domain = curves[pick].domain();
            let on = |share: f64| curves[pick].evaluate(domain.start() + share * domain.length());
            let share = [0.0, rng.unit(), rng.unit()][usize::try_from(rng.below(3)).unwrap()];
            let near = [0.5, 1.0, 1.5, 40.0, 1e4][usize::try_from(rng.below(5)).unwrap()];
            let aim = on(share).unwrap() + any_direction(&mut rng) * (near * T);
            // A start that is itself near the boundary, or anywhere.
            let start = if rng.below(2) == 0 {
                let from = on(rng.unit()).unwrap();
                from + any_direction(&mut rng)
                    * ([2.0, 30.0, 1e5][usize::try_from(rng.below(3)).unwrap()] * T)
            } else {
                let mut c = |size: f64| (1.3 * rng.unit() - 0.15) * size;
                point_in(&frame, [c(12.0), c(10.0), c(8.0)])
            };
            let expected = match known.membership(start, 1.001 * T) {
                Membership::Inside => PointInSolid::Inside,
                Membership::Outside => PointInSolid::Outside,
                Membership::InBand => continue,
            };
            if (aim - start).length() < 100.0 * T {
                continue;
            }
            match solid.cast(start, aim - start).unwrap() {
                None => dropped += 1,
                Some(found) => {
                    assert_eq!(found, expected, "{}: {start:?} to {aim:?}", known.name);
                    right += 1;
                }
            }
        }
    }
    assert!(dropped > 300 && right > 1000, "{dropped} {right}");
}

// --- how near a ray comes to a curve -----------------------------------------

fn ray(from: Point3, along: Vector3) -> Line {
    let far = ParameterRange::new(0.0, 100.0).unwrap();
    Line::new(from, along, far, tolerance()).unwrap()
}

/// One of each kind of curve that an edge can be on.
fn curves(frame: Frame) -> Vec<Arc<dyn Curve + Send + Sync>> {
    let tol = tolerance();
    let range = |a: f64, b: f64| ParameterRange::new(a, b).unwrap();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0, 1.0];
    let points = [
        [0.0, 0.0, 0.0],
        [3.0, 5.0, 1.0],
        [6.0, -4.0, 2.0],
        [8.0, 3.0, 5.0],
        [2.0, 2.0, 7.0],
    ];
    let points = points.map(|at| point_in(&frame, at)).to_vec();
    let weights = vec![1.0, 2.0, 0.5, 1.0, 1.0];
    let knots = KnotVector::new(3, knots).unwrap();
    vec![
        Arc::new(Line::new(frame.origin(), frame.x_axis(), range(-3.0, 9.0), tol).unwrap()),
        Arc::new(Circle::new(frame, 5.0, range(1.0, 5.0), tol).unwrap()),
        Arc::new(Ellipse::new(frame, 2.0, 7.0, range(0.0, 6.0), tol).unwrap()),
        Arc::new(NurbsCurve::new(knots, points, weights).unwrap()),
    ]
}

/// The least distance from the ray to the curve, by dense samples and then by
/// closing in on the nearest one.
fn sampled_gap(ray: &Line, curve: &dyn Curve) -> f64 {
    let domain = curve.domain();
    let gap = |t: f64| {
        let t = t.clamp(domain.start(), domain.end());
        let nearest = ray.nearest_point(curve.evaluate(t).unwrap());
        nearest.unwrap().distance
    };
    let (mut middle, mut step) = (domain.start(), domain.length());
    for _ in 0..12 {
        let around = (-400..=400).map(|k| middle + step * f64::from(k) / 400.0);
        middle = around.min_by(|a, b| gap(*a).total_cmp(&gap(*b))).unwrap();
        step /= 50.0;
    }
    gap(middle)
}

#[test]
fn a_ray_passes_near_a_curve_where_dense_samples_do() {
    let mut rng = Rng::new(11);
    let (mut near, mut clear) = (0, 0);
    let frame = Placements::new(12, 40.0, Tolerance::new(1e-9, 1e-11).unwrap())
        .unwrap()
        .general();
    for curve in curves(frame) {
        for _ in 0..60 {
            let mut c = || 24.0 * rng.unit() - 12.0;
            let start = point_in(&frame, [c(), c(), c()]);
            let ray = ray(start, any_direction(&mut rng));
            let gap = sampled_gap(&ray, curve.as_ref());
            for (reach, expected) in [
                (T, gap < T),
                (gap * 1.01, true),
                (gap * 0.99, false),
                (gap * 1.000_1, true),
                (gap * 0.999_9, false),
            ] {
                let found = passes_near(&ray, curve.as_ref(), reach).unwrap();
                assert_eq!(found, expected, "gap {gap:e}, reach {reach:e}");
                *(if found { &mut near } else { &mut clear }) += 1;
            }
        }
    }
    assert!(near > 400 && clear > 400, "{near} {clear}");
}

/// Strictly closer: just under the reach is near, and just over it is not.
/// Exactly at it no halving settles it, and the ray is given up.
#[test]
fn a_ray_at_the_reach_from_an_edge_is_in_doubt() {
    let edge = Line::between(p(5.0, -4.0, 0.0), p(5.0, 4.0, 0.0), tolerance()).unwrap();
    let along = Vector3::new(1.0, 0.0, 0.0);
    for (height, near) in [
        (T * (1.0 - 1e-9), true),
        (T, true),
        (T * (1.0 + 1e-4), false),
    ] {
        let found = passes_near(&ray(p(0.0, 0.3, height), along), &edge, T);
        assert_eq!(found, Ok(near), "{height:e}");
    }
}

/// A point exactly at the reach from an edge is off it, and a ray away from the
/// edge does not come nearer.
#[test]
fn a_ray_that_leaves_an_edge_behind_does_not_pass_near_it() {
    let edge = Line::between(p(0.0, -4.0, 0.0), p(0.0, 4.0, 0.0), tolerance()).unwrap();
    let start = p(T, 0.0, 0.0);
    for (along, near) in [
        (Vector3::new(1.0, 0.0, 0.0), false),
        (Vector3::new(1.0, 5.0, 1.0), false),
        (Vector3::new(0.01, 0.0, 1.0), false),
        (Vector3::new(-0.01, 0.0, 1.0), true),
        (Vector3::new(-1.0, 0.0, 1.0), true),
    ] {
        let found = passes_near(&ray(start, along), &edge, T);
        assert_eq!(found, Ok(near), "{along:?}");
    }
}

#[test]
fn a_ray_beside_a_parallel_edge_is_given_up_after_a_fixed_number_of_steps() {
    let edge = Line::between(p(0.0, 0.0, 0.0), p(80.0, 0.0, 0.0), tolerance()).unwrap();
    let ray = ray(p(-1.0, T * 1.001, 0.0), Vector3::new(1.0, 0.0, 0.0));
    assert_eq!(passes_near(&ray, &edge, T), Ok(true));
}
