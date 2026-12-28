//! Splines with a cylinder against other ways to the same answer: P5-16's
//! solver, on lines, circles and ellipses written as splines; the plane, for
//! curves that stand in a plane through the axis; and the dense sampling of
//! `curve_spline_oracle`, which shares no code with the solver.

use crate::curve_conic_cylinder::{Stream, cylinder_of, from_axis};
use crate::curve_conic_cylinder_flat::{centre_of_curvature, nudge, placed_pair, placement};
use crate::curve_roots::{BINARY, below, binary_tol, point, solve, vector};
use crate::curve_spline_oracle::{judged, random_graph, samples, shape};
use crate::curve_spline_plane::floor;
use crate::fixtures::{cylinder, frame, range, tol};
use crate::splines::{Random, Twin};
use geometry::{Circle, Cylinder, Ellipse, Frame, Line, ParameterRange, Point3};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection::LiesIn;
use std::f64::consts::{PI, TAU};

const T: f64 = BINARY;

/// Checks that the spline of `twin` meets `on` as the curve itself does: the
/// same contacts, each at the same distance from the wall, and at the same point
/// too if the two are on a slope there. How many points there are.
fn compare(twin: &Twin, on: &Cylinder, tolerance: Tolerance, about: &str) -> usize {
    let linear = tolerance.linear();
    let exact = solve(&*twin.curve, on, tolerance);
    let found = solve(&twin.spline, on, tolerance);
    let shown = || format!("{about}: {exact:#?}, {found:#?}, {:?}, {on:?}", twin.spline);
    if let (LiesIn { deviation: a, .. }, LiesIn { deviation: b, .. }) = (&exact, &found) {
        assert!((a - b).abs() < 1e-3 * linear, "{}", shown());
        return 0;
    }
    assert_eq!(shape(&exact), shape(&found), "{}", shown());
    let gap = |p: Point3| from_axis(on.frame(), p) - on.radius();
    for (a, b) in exact.points().iter().zip(found.points()) {
        let off = (gap(a.point) - gap(b.point)).abs();
        assert!(off < 1e-3 * linear, "{off}: {}", shown());
    }
    found.points().len()
}

/// A line, a circle or an ellipse `offset` mm from the origin, and a cylinder of
/// a random axis, whose wall is beside a random point of the curve, one end of it
/// or its nearest or furthest point from the axis.
fn random_pair(random: &mut Random, offset: f64) -> (Twin, Cylinder) {
    let from = random.direction().map(|x| x * offset);
    let (size, other) = (random.between(1.0, 100.0), random.between(1.0, 100.0));
    let on = frame(from, random.direction(), random.direction());
    let twin = match random.below(3) {
        0 => {
            let along = vector(random.direction());
            let domain = range(-random.between(1.0, 50.0), random.between(1.0, 50.0));
            Twin::line(Line::new(point(from), along, domain, tol()).unwrap())
        }
        1 => Twin::circle(Circle::new(on, size, random.arc(), tol()).unwrap()),
        _ => Twin::ellipse(Ellipse::new(on, size, other, random.arc(), tol()).unwrap()),
    };
    let beside = random.direction().map(|x| 30.0 * x);
    let origin = [0, 1, 2].map(|i| from[i] + beside[i]);
    let axis = frame(origin, random.direction(), random.direction());
    let domain = twin.curve.domain();
    let distance = |t: f64| from_axis(&axis, twin.curve.evaluate(t).unwrap());
    let steps = 256;
    let at =
        |i: usize| (domain.start() + domain.length() * i as f64 / steps as f64).min(domain.end());
    let extreme = |side: f64| {
        let towards = |t: f64| side * distance(t);
        let best = (0..=steps)
            .map(at)
            .max_by(|&a, &b| towards(a).total_cmp(&towards(b)));
        refine(&towards, best.unwrap(), domain)
    };
    let t = match random.below(5) {
        0 => extreme(1.0),
        1 => extreme(-1.0),
        2 => domain.start(),
        3 => domain.end(),
        _ => random.between(domain.start(), domain.end()),
    };
    let beside = random.pick(&[-1.5, -0.9, -0.3, 0.3, 0.9, 1.5]) * tol().linear();
    let radius = (distance(t) + beside).max(0.1);
    let wall = cylinder(axis, radius, ParameterRange::FULL_TURN, (-1e7, 1e7));
    (twin, wall)
}

/// Where `f` is largest within a 256th of `domain` of `near`, by ternary search.
fn refine(f: &dyn Fn(f64) -> f64, near: f64, domain: ParameterRange) -> f64 {
    let step = domain.length() / 256.0;
    let mut low = (near - step).max(domain.start());
    let mut high = (near + step).min(domain.end());
    for _ in 0..100 {
        let third = (high - low) / 3.0;
        if f(low + third) < f(high - third) {
            low += third;
        } else {
            high -= third;
        }
    }
    0.5 * (low + high)
}

#[test]
fn a_line_circle_or_ellipse_as_a_spline_meets_a_cylinder_as_the_curve_itself_does() {
    for (offset, seed) in [(0.0, 11), (1e4, 12), (1e6, 13)] {
        let mut random = Random(seed);
        let mut points = 0;
        for case in 0..500 {
            let (twin, wall) = random_pair(&mut random, offset);
            points += compare(&twin, &wall, tol(), &format!("case {case} at {offset}"));
        }
        assert!(points > 500, "{points} at {offset}");
    }
}

/// The end is on the wall to rounding, and the line runs away from it. As a `Line`
/// it gets either contact there, by the last bit.
#[test]
fn a_line_that_starts_or_ends_on_the_wall_crosses_it_there_as_a_spline() {
    let mut random = Random(18);
    for offset in [0.0, 1e4, 1e6] {
        for case in 0..500 {
            let origin = random.direction().map(|x| x * offset);
            let axis = frame(origin, random.direction(), random.direction());
            let (radius, angle) = (random.between(1.0, 100.0), random.between(0.0, TAU));
            let out = axis.x_axis() * angle.cos() + axis.y_axis() * angle.sin();
            let along = vector(random.direction());
            let along = along * (1.0 / along.length());
            if along.dot(out).abs() < 0.1 {
                continue;
            }
            let height = axis.z_axis() * random.between(-20.0, 20.0);
            let on_the_wall = axis.origin() + out * radius + height;
            let (from, end) = [(on_the_wall, 0.0), (on_the_wall - along * 5.0, 5.0)][case % 2];
            let line = Line::new(from, along, range(0.0, 5.0), tol()).unwrap();
            let wall = cylinder(axis, radius, ParameterRange::FULL_TURN, (-1e3, 1e3));
            let spline = NurbsCurve::from_line(&line).unwrap();
            let found = solve(&spline, &wall, tol());
            let mut points = found.points().iter();
            let at = points.find(|p| p.parameter == end).map(|p| p.contact);
            assert_eq!(at, Some(Transversal), "case {case}: {line:?}, {wall:?}");
        }
    }
}

/// The families of `curve_conic_cylinder_flat`, which it checks against its own
/// sampler: flat peaks, cylinders that osculate the ellipse, and ellipses that
/// hug the cylinder.
#[test]
fn ellipses_flat_against_a_cylinder_meet_it_as_splines_as_they_do_themselves() {
    let fine = Tolerance::new(1e-6, 1e-11).unwrap();
    let linear = fine.linear();
    let mut random = Stream(0x5851_F42D_4C95_7F2D);
    let mut points = [0; 3];
    for case in 0..900 {
        let start = PI * random.next();
        let (a, b) = (5.0 + 4.5 * random.next(), 5.0 + 4.5 * random.next());
        let family = case % 3;
        let (radii, start, at, radius) = match family {
            0 => {
                let c = 10.0 + 9.5 * random.next();
                let b = (a * a + a * c).sqrt() * (1.0 + nudge(&mut random));
                let beside = 1e4 * linear * nudge(&mut random);
                ((a, b), start, [c, 0.0], a + c + beside)
            }
            1 => {
                let t = PI * random.next();
                let scale = 1.0 + nudge(&mut random);
                let at = centre_of_curvature(a, b, t).map(|x| x * scale);
                let radius = (a * t.cos() - at[0]).hypot(b * t.sin() - at[1]);
                let start = if case % 2 == 0 {
                    t + 1e-2 * random.next()
                } else {
                    start
                };
                ((a, b), start, at, radius)
            }
            _ => {
                let mut near = || 4.0 * linear * random.next();
                let (radii, at) = ((a + near(), a + near()), [near(), near()]);
                (radii, start, at, a)
            }
        };
        if radius < 1e-2 {
            continue;
        }
        let tilt = random.next();
        let (ellipse, wall) =
            placed_pair(&placement(&mut random), radii, (tilt, start), at, radius);
        points[family] += compare(
            &Twin::ellipse(ellipse),
            &wall,
            fine,
            &format!("case {case}"),
        );
    }
    assert!(points.iter().all(|&count| count > 200), "{points:?}");
}

/// Circles of 1 m to 1 km in radius that pass a cylinder of radius 1 mm at its
/// wall, seen along the axis or askew.
#[test]
fn a_circle_far_larger_than_the_cylinder_touches_it_or_misses_it_as_a_spline_too() {
    let mut random = Random(14);
    let mut points = 0;
    for case in 0..300 {
        let rho = 10f64.powf(random.between(3.0, 6.0));
        let start = random.between(-3.0, 3.0);
        let near = random.between(-0.5, 0.5);
        let inside = random.pick(&[-1.0, 1.0]);
        let gap = random.pick(&[-1.5, -0.9, -0.3, 0.3, 0.9, 1.5]) * tol().linear();
        // The axis is `1 + gap` from the circle at the angle `near`, in its plane.
        let reach = rho + inside * (1.0 + gap);
        let axis = frame(
            [reach * near.cos(), reach * near.sin(), 0.0],
            [0.0, 0.0, 1.0],
            random.direction(),
        );
        let wall = cylinder(axis, 1.0, ParameterRange::FULL_TURN, (-1e3, 1e3));
        let flat = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let turn = range(start, start + TAU);
        let twin = Twin::circle(Circle::new(flat, rho, turn, tol()).unwrap());
        points += compare(&twin, &wall, tol(), &format!("case {case}, {rho}, {gap}"));
    }
    assert!(points > 200, "{points}");
}

/// `graph`, whose height is over the plane `z = 0`, in a plane through the axis
/// with its height outside a wall of `radius`.
fn upright(graph: &NurbsCurve, radius: f64) -> NurbsCurve {
    let points = graph.control_points().iter();
    let points = points.map(|p| point([radius + p.z, 0.0, p.x])).collect();
    NurbsCurve::new(graph.knots().clone(), points, graph.weights().to_vec()).unwrap()
}

#[test]
fn a_curve_in_a_plane_through_the_axis_meets_the_wall_as_it_meets_a_plane() {
    let mut random = Random(15);
    let mut points = 0;
    for case in 0..500 {
        let graph = random_graph(&mut random);
        let radius = random.pick(&[1.0, 32.0]);
        let exact = solve(&graph, &floor(), binary_tol());
        let found = solve(&upright(&graph, radius), &cylinder_of(radius), binary_tol());
        let about = format!("case {case}: {exact:?}, {found:?}, {graph:?}");
        assert_eq!(shape(&exact), shape(&found), "{about}");
        for (a, b) in exact.points().iter().zip(found.points()) {
            let off = (a.point.z - (b.point.x - radius)).abs();
            assert!(off < 1e-8 * T, "{off}: {about}");
        }
        points += exact.points().len();
    }
    assert!(points > 500, "{points}");
}

/// A rational curve that runs along the wall of `radius`, a few times the
/// tolerance from it or many, and sideways as far as moves it out by as much.
fn random_hug(random: &mut Random, radius: f64) -> NurbsCurve {
    let graph = random_graph(random);
    let size = graph.control_points().iter().map(|p| p.z.abs());
    let sideways = (radius * size.fold(0.0, f64::max)).sqrt();
    let points = graph.control_points().iter();
    let points = points
        .map(|p| {
            let y = random.between(-sideways, sideways);
            point([radius + p.z, y, p.x])
        })
        .collect();
    NurbsCurve::new(graph.knots().clone(), points, graph.weights().to_vec()).unwrap()
}

#[test]
fn random_rational_splines_along_a_wall_give_what_dense_sampling_does() {
    let mut random = Random(16);
    let (mut called, mut touches, mut inside) = (0, 0, 0);
    for case in 0..500 {
        let radius = random.pick(&[1.0, 8.0]);
        let curve = random_hug(&mut random, radius);
        let gap = |p: [f64; 3]| p[0].hypot(p[1]) - radius;
        let Some(expected) = judged(&samples(&curve, gap), 1e-9 * T) else {
            continue;
        };
        called += 1;
        let result = solve(&curve, &cylinder_of(radius), binary_tol());
        let about = format!("case {case}: {expected:?}, {result:?}, {curve:?}");
        match (&expected, &result) {
            (Err(largest), LiesIn { deviation, .. }) => {
                assert!((largest - deviation).abs() < 1e-8 * T, "{about}");
                inside += 1;
            }
            (Ok(expected), found) if !matches!(found, LiesIn { .. }) => {
                let found = found.points();
                assert_eq!(expected.len(), found.len(), "{about}");
                for ((contact, height), found) in expected.iter().zip(found) {
                    let p = found.point;
                    assert_eq!(*contact, found.contact, "{about}");
                    let off = (gap([p.x, p.y, p.z]) - height).abs();
                    assert!(off < 1e-8 * T, "{off}: {about}");
                    touches += usize::from(*contact == Tangent);
                }
            }
            _ => panic!("{about}"),
        }
    }
    assert!(
        called > 480 && touches > 200 && inside > 20,
        "{called}, {touches}, {inside}"
    );
}

/// `curve` as it is in the model's axes, in those of `to`.
fn moved(curve: &NurbsCurve, to: &Frame) -> NurbsCurve {
    let points = curve.control_points().iter();
    let points =
        points.map(|p| to.origin() + to.x_axis() * p.x + to.y_axis() * p.y + to.z_axis() * p.z);
    let weights = curve.weights().to_vec();
    NurbsCurve::new(curve.knots().clone(), points.collect(), weights).unwrap()
}

#[test]
fn running_a_spline_backwards_inserting_knots_or_moving_both_changes_no_contact() {
    let mut random = Random(17);
    for case in 0..500 {
        let radius = random.pick(&[1.0, 8.0]);
        let curve = random_hug(&mut random, radius);
        let wall = cylinder_of(radius);
        let result = shape(&solve(&curve, &wall, binary_tol()));
        let back = curve.reversed().unwrap();
        let mut back = shape(&solve(&back, &wall, binary_tol()));
        back.1.reverse();
        assert_eq!(result, back, "case {case}: {curve:?}");
        let knot = random.between(0.001, below(1.0));
        let cut = curve.insert_knot(knot, 1 + random.below(curve.degree()));
        let cut = shape(&solve(&cut.unwrap(), &wall, binary_tol()));
        assert_eq!(result, cut, "case {case}, a knot at {knot}: {curve:?}");
        let to = random.direction().map(|x| 1e3 * x);
        let to = frame(to, random.direction(), random.direction());
        let wall = cylinder(to, radius, ParameterRange::FULL_TURN, (-10.0, 10.0));
        let curve = moved(&curve, &to);
        let moved = shape(&solve(&curve, &wall, binary_tol()));
        assert_eq!(result, moved, "case {case}: {curve:?}, {wall:?}");
    }
}
