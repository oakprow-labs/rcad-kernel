//! Random splines: against the same curves in closed form, against crossings
//! and stretches that were chosen first, and moved, at scales from 0.01 mm to
//! 10 m and up to 10 m from the origin.

use crate::curve_curve_random::{SCALES, flat, nearly_touching, out, world, wrapped};
use crate::curve_curve_splines::{graph, polyline};
use crate::curve_curve_support::solve;
use crate::fixtures::{range, tol};
use crate::splines::{Random, Twin};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, RigidTransform, Surface,
};
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::{Contact, CurveCurveIntersection, intersect_curve_curve};
use std::f64::consts::TAU;

fn twin(curve: &dyn Curve) -> Twin {
    let any = curve.as_any();
    if let Some(line) = any.downcast_ref::<Line>() {
        Twin::line(*line)
    } else if let Some(circle) = any.downcast_ref::<Circle>() {
        Twin::circle(*circle)
    } else {
        Twin::ellipse(*any.downcast_ref::<Ellipse>().unwrap())
    }
}

fn plane_of(on: Frame) -> Plane {
    let wide = range(-10.0, 10.0);
    Plane::new(on, wide, wide, tol()).unwrap()
}

/// Whether the points of `result` are those of `expected` with the parameters
/// mapped by `first` and `second`, on the curves `on`: less than `within` mm
/// apart along each, and as many stretches of the same lengths.
fn agree(
    result: &CurveCurveIntersection,
    expected: &CurveCurveIntersection,
    [first, second]: [&dyn Fn(f64) -> f64; 2],
    on: [&dyn Curve; 2],
    within: f64,
) -> bool {
    let near = |curve: &dyn Curve, a: f64, b: f64| {
        let at = |t: f64| {
            let d = curve.domain();
            curve.evaluate(t.clamp(d.start(), d.end())).unwrap()
        };
        (at(a) - at(b)).length() < within
    };
    let points = result.points().len() == expected.points().len()
        && expected.points().iter().all(|e| {
            result.points().iter().any(|p| {
                near(on[0], p.parameter_first, first(e.parameter_first))
                    && near(on[1], p.parameter_second, second(e.parameter_second))
                    && p.contact == e.contact
            })
        });
    let ends = |r: ParameterRange, map: &dyn Fn(f64) -> f64| [map(r.start()), map(r.end())];
    let same = |curve: &dyn Curve, a: [f64; 2], b: [f64; 2]| {
        near(curve, a[0], b[0]) && near(curve, a[1], b[1])
    };
    let stay = |t: f64| t;
    points
        && result.overlaps().len() == expected.overlaps().len()
        && expected.overlaps().iter().all(|e| {
            result.overlaps().iter().any(|o| {
                let (a, b) = (ends(o.range_first, &stay), ends(o.range_second, &stay));
                same(on[0], a, ends(e.range_first, first))
                    && same(on[1], b, ends(e.range_second, second))
                    && o.same_direction == e.same_direction
            })
        })
}

/// The answer for two curves and for the same as splines, one and both.
fn compare_twins(a: &dyn Curve, b: &dyn Curve, on: &dyn Surface, size: f64, case: usize) -> usize {
    let Ok(expected) = intersect_curve_curve(a, b, on, tol()) else {
        return 0;
    };
    let (p, q) = (twin(a), twin(b));
    let to_first = |t: f64| p.parameter(t);
    let to_second = |t: f64| q.parameter(t);
    let stay = |t: f64| t;
    let within = 1e-6 * size.max(10.0);
    let mixed = solve(&p.spline, b, on, tol());
    assert!(
        agree(
            &mixed,
            &expected,
            [&to_first, &stay],
            [&p.spline, b],
            within
        ),
        "case {case}, size {size}: {mixed:?} for {expected:?}"
    );
    let both = solve(&p.spline, &q.spline, on, tol());
    let curves: [&dyn Curve; 2] = [&p.spline, &q.spline];
    assert!(
        agree(&both, &expected, [&to_first, &to_second], curves, within),
        "case {case}, size {size}: {both:?} for {expected:?}"
    );
    expected.points().len()
}

#[test]
fn splines_on_a_plane_meet_as_the_same_curves_in_closed_form() {
    let mut random = Random(361);
    let mut points = 0;
    for case in 0..400 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let (a, b) = (flat(&mut random, on, size), flat(&mut random, on, size));
        points += compare_twins(&*a.curve, &*b.curve, &plane_of(on), size, case);
    }
    assert!(points > 100, "{points}");
}

#[test]
fn splines_on_a_cylinder_meet_as_the_same_curves_in_closed_form() {
    let mut random = Random(362);
    let mut points = 0;
    for case in 0..400 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        let (a, b) = (
            wrapped(&mut random, on, size),
            wrapped(&mut random, on, size),
        );
        let height = range(-10.0 * size, 10.0 * size);
        let can = Cylinder::new(on, size, ParameterRange::FULL_TURN, height, tol()).unwrap();
        points += compare_twins(&*a.curve, &*b.curve, &can, size, case);
    }
    assert!(points > 100, "{points}");
}

#[test]
fn splines_that_nearly_touch_do_as_the_same_curves_in_closed_form() {
    let mut random = Random(363);
    let mut points = 0;
    for case in 0..200 {
        let on = world(&mut random);
        let size = random.pick(&SCALES);
        // Away from where the last bits decide.
        let by = random.pick(&[-9.0, -3.0, -0.7, 0.0, 0.7, 1.4, 5.0]) + random.between(0.0, 0.2);
        let (a, b) = nearly_touching(&mut random, on, size, by * tol().linear(), true);
        points += compare_twins(&*a, &*b, &plane_of(on), size, case);
    }
    assert!(points > 100, "{points}");
}

/// Away from its knots, so that the touch is not beside one of them.
#[test]
fn a_large_circle_that_touches_a_line_between_its_knots_has_one_point() {
    let mut random = Random(384);
    for case in 0..150 {
        let on = world(&mut random);
        let (radius, turn) = (random.between(5e4, 5e5), random.between(0.3, 1.2));
        let ring = Circle::new(on, radius, ParameterRange::FULL_TURN, tol()).unwrap();
        let out_by = radius + random.between(-0.95, 0.95) * tol().linear();
        let (sin, cos) = turn.sin_cos();
        let at = |along: f64| {
            out(
                on,
                [out_by * cos - along * sin, out_by * sin + along * cos, 0.0],
            )
        };
        let long = random.between(0.1, 1.0) * radius;
        let line = Line::between(at(-long), at(0.7 * long), tol()).unwrap();
        let (p, q) = (twin(&ring).spline, twin(&line).spline);
        for (a, b) in [(&p as &dyn Curve, &line as &dyn Curve), (&p, &q)] {
            let result = solve(a, b, &plane_of(on), tol());
            assert_eq!(result.points().len(), 1, "case {case}: {result:?}");
            assert_eq!(result.points()[0].contact, Contact::Tangent, "case {case}");
        }
    }
}

/// Where a large curve leaves the tolerance its distance grows by less than its
/// rounding from one place looked at to the next.
#[test]
fn large_splines_that_touch_have_one_point() {
    touch_once(1e5, 300);
}

/// Here a place along a curve is only known to more than the tolerance.
#[test]
fn splines_half_a_kilometre_wide_that_touch_have_one_point() {
    touch_once(5e5, 200);
}

fn touch_once(size: f64, cases: usize) {
    let mut random = Random(369);
    for case in 0..cases {
        let on = world(&mut random);
        let by = random.between(-0.95, 0.95) * tol().linear();
        let (a, b) = nearly_touching(&mut random, on, size, by, true);
        let (p, q) = (twin(&*a).spline, twin(&*b).spline);
        for (a, b) in [(&p as &dyn Curve, &*b), (&*a, &q as &dyn Curve), (&p, &q)] {
            let result = solve(a, b, &plane_of(on), tol());
            let what = format!("case {case}, by {by}: {result:?}");
            assert_eq!(result.points().len(), 1, "{what}");
            assert_eq!(result.points()[0].contact, Contact::Tangent, "{what}");
        }
    }
}

#[test]
fn splines_of_arcs_of_one_circle_or_ellipse_share_what_the_arcs_do() {
    let mut random = Random(368);
    for case in 0..40 {
        let on = world(&mut random);
        let size = random.pick(&[0.05, 1.0, 5.0]);
        let short = size * random.pick(&[1.0, 0.6]);
        let up = random.pick(&[1.0, -1.0]);
        let turned = Frame::new(on.origin(), on.z_axis() * up, on.x_axis(), tol()).unwrap();
        let (first, second) = (random.arc(), random.arc());
        let a = Ellipse::new(on, size, short, first, tol()).unwrap();
        let b = Ellipse::new(turned, size, short, second, tol()).unwrap();
        compare_twins(&a, &b, &plane_of(on), size, case);
    }
}

/// Bernstein coefficients on 0 to 8 of the product of `x - root` for `roots`
/// and of `lead`.
fn product_of(lead: f64, roots: &[f64]) -> Vec<f64> {
    let mut c = vec![lead];
    for root in roots {
        let n = c.len() as f64;
        c = (0..=c.len())
            .map(|k| {
                let share = k as f64 / n;
                let before = if k > 0 { c[k - 1] } else { 0.0 };
                let here = c.get(k).copied().unwrap_or(0.0);
                share * before * (8.0 - root) - (1.0 - share) * here * root
            })
            .collect();
    }
    c
}

/// `curve`, `scale` times as large, in the plane of `on`.
fn placed(curve: &NurbsCurve, on: Frame, scale: f64) -> NurbsCurve {
    let points = curve.control_points().iter();
    let points = points.map(|p| out(on, [p.x * scale, p.y * scale, 0.0]));
    NurbsCurve::new(
        curve.knots().clone(),
        points.collect(),
        curve.weights().to_vec(),
    )
    .unwrap()
}

/// `curve` with a few more knots, and over the parameters `a u + b`.
fn rewritten(random: &mut Random, curve: &NurbsCurve, a: f64, b: f64) -> NurbsCurve {
    let mut curve = curve.clone();
    for _ in 0..random.below(4) {
        let domain = curve.domain();
        let u = domain.start() + domain.length() * random.between(0.05, 0.95);
        curve = curve.insert_knot(u, 1).unwrap();
    }
    let knots = curve.knots().as_slice().iter().map(|u| a * u + b).collect();
    let knots = KnotVector::new(curve.degree(), knots).unwrap();
    NurbsCurve::new(
        knots,
        curve.control_points().to_vec(),
        curve.weights().to_vec(),
    )
    .unwrap()
}

/// Two graphs whose difference has the chosen roots, each simple or double.
#[test]
fn random_splines_cross_and_touch_at_the_chosen_places() {
    let mut judged = 0;
    let mut random = Random(364);
    for case in 0..200 {
        let (on, scale) = (world(&mut random), random.pick(&[0.05, 1.0, 100.0]));
        let mut roots = Vec::new();
        let mut chosen = Vec::new();
        let count = 1 + random.below(4);
        for i in 0..count {
            let wide = 7.0 / count as f64;
            let root = 0.5 + wide * (i as f64 + random.between(0.2, 0.8));
            let double = random.below(3) == 0;
            roots.push(root);
            if double {
                roots.push(root);
            }
            let contact = if double {
                Contact::Tangent
            } else {
                Contact::Transversal
            };
            chosen.push((root, contact));
        }
        let mut apart = product_of(1.0, &roots);
        let most = apart.iter().fold(0.0, |most: f64, c| most.max(c.abs()));
        apart.iter_mut().for_each(|c| *c *= 4.0 / most);
        // Between two places closer than this the curves need not part.
        let gap = |x: f64| graph(&apart).evaluate(x).unwrap().y.abs() * scale;
        let mut pairs = chosen.windows(2);
        if pairs.any(|w| gap(0.5 * (w[0].0 + w[1].0)) < 20.0 * tol().linear()) {
            continue;
        }
        judged += 1;
        let base: Vec<f64> = apart.iter().map(|_| random.between(-3.0, 3.0)).collect();
        let over: Vec<f64> = base.iter().zip(&apart).map(|(a, b)| a + b).collect();
        let first = placed(&graph(&base), on, scale);
        let (a, b) = (random.between(0.1, 10.0), random.between(-50.0, 50.0));
        let second = rewritten(&mut random, &placed(&graph(&over), on, scale), a, b);
        let result = solve(&first, &second, &plane_of(on), tol());
        let what = format!("case {case}, scale {scale}: {chosen:?} {result:?}");
        assert!(result.overlaps().is_empty(), "{what}");
        assert_eq!(result.points().len(), chosen.len(), "{what}");
        for (p, (root, contact)) in result.points().iter().zip(chosen) {
            assert_eq!(p.contact, contact, "{what}");
            // Where the two are nearest at a touch is only known to the root of
            // the rounding.
            let within = if contact == Contact::Tangent {
                1e-3
            } else {
                1e-6
            };
            assert!((p.parameter_first - root).abs() < within, "{what}");
            assert!(
                (p.parameter_second - a * root - b).abs() < a * within,
                "{what}"
            );
        }
    }
    assert!(judged > 100, "{judged}");
}

/// A smooth spline of degree 2 to 5 that runs on to the right as it bends.
fn drawn(random: &mut Random) -> NurbsCurve {
    let degree = 2 + random.below(4);
    let count = degree + 1 + random.below(6);
    let mut knots = vec![0.0; degree + 1];
    for _ in 0..count - degree - 1 {
        knots.push(knots[knots.len() - 1] + random.between(0.3, 1.5));
    }
    let end = knots[knots.len() - 1] + random.between(0.3, 1.5);
    knots.extend(vec![end; degree + 1]);
    let points = (0..count)
        .map(|i| {
            let (x, y) = (i as f64 * 2.0, random.between(-2.0, 2.0));
            geometry::Point3::new(x + random.between(-0.5, 0.5), y, 0.0)
        })
        .collect();
    let weights = (0..count).map(|_| random.between(0.5, 2.0)).collect();
    NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, weights).unwrap()
}

#[test]
fn random_parts_of_one_spline_share_what_both_cover() {
    let mut random = Random(365);
    let mut stretches = 0;
    for case in 0..150 {
        let (on, scale) = (world(&mut random), random.pick(&[0.05, 1.0, 100.0]));
        let whole = placed(&drawn(&mut random), on, scale);
        let end = whole.domain().end();
        let mut part = || {
            let from = random.between(0.0, 0.7);
            let to = from + random.between(0.1, 1.0 - from);
            (from * end, to * end)
        };
        let (p, q) = (part(), part());
        let (low, high) = (p.0.max(q.0), p.1.min(q.1));
        if (low - high).abs() < 1e-3 {
            continue;
        }
        let first = whole.restrict(range(p.0, p.1)).unwrap();
        let second = whole.restrict(range(q.0, q.1)).unwrap();
        let (a, b) = (random.between(0.1, 10.0), random.between(-50.0, 50.0));
        let mut second = rewritten(&mut random, &second, a, b);
        let backward = random.below(2) == 0;
        if backward {
            second = second.reversed().unwrap();
        }
        let result = solve(&first, &second, &plane_of(on), tol());
        let what = format!("case {case}: {p:?} {q:?} {result:?}");
        assert!(result.points().is_empty(), "{what}");
        if low > high {
            assert!(result.is_empty(), "{what}");
            continue;
        }
        stretches += 1;
        let [o] = result.overlaps() else {
            panic!("{what}");
        };
        let close = |x: f64, y: f64| (x - y).abs() < 1e-6 / scale.min(1.0);
        assert!(close(o.range_first.start(), low), "{what}");
        assert!(close(o.range_first.end(), high), "{what}");
        assert_eq!(o.same_direction, !backward, "{what}");
    }
    assert!(stretches > 60, "{stretches}");
}

/// Where two segments cross, as shares of both.
fn crossing(a: [[f64; 3]; 2], b: [[f64; 3]; 2]) -> (f64, f64) {
    let way = |s: [[f64; 3]; 2]| [s[1][0] - s[0][0], s[1][1] - s[0][1]];
    let cross = |u: [f64; 2], v: [f64; 2]| u[0] * v[1] - u[1] * v[0];
    let (u, v) = (way(a), way(b));
    let from = way([a[0], b[0]]);
    (cross(from, v) / cross(u, v), cross(from, u) / cross(u, v))
}

#[test]
fn random_polylines_cross_where_their_segments_do() {
    let mut random = Random(366);
    let (mut judged, mut crossings) = (0, 0);
    for case in 0..500 {
        let (on, scale) = (world(&mut random), random.pick(&[0.05, 1.0, 100.0]));
        let closed = random.below(2) == 0;
        let mut corners = |count: usize| {
            let mut points: Vec<[f64; 3]> = (0..count)
                .map(|_| [random.between(-4.0, 4.0), random.between(-4.0, 4.0), 0.0])
                .collect();
            if closed {
                points.push(points[0]);
            }
            points
        };
        let (p, q) = (corners(5), corners(4));
        let mut expected = Vec::new();
        let mut clear = true;
        for (i, a) in p.windows(2).enumerate() {
            for (j, b) in q.windows(2).enumerate() {
                let (s, t) = crossing([a[0], a[1]], [b[0], b[1]]);
                let near = |s: f64| s > -0.01 && s < 1.01;
                let inside = |s: f64| s > 0.01 && s < 0.99;
                if near(s) && near(t) {
                    clear &= inside(s) && inside(t);
                    expected.push((i as f64 + s, j as f64 + t));
                }
            }
        }
        if !clear {
            continue;
        }
        judged += 1;
        crossings += expected.len();
        let first = placed(&polyline(&p), on, scale);
        let second = placed(&polyline(&q), on, scale);
        let result = solve(&first, &second, &plane_of(on), tol());
        let what = format!("case {case}: {expected:?} {result:?}");
        assert!(result.overlaps().is_empty(), "{what}");
        assert_eq!(result.points().len(), expected.len(), "{what}");
        for (s, t) in expected {
            let found = result.points().iter().any(|p| {
                (p.parameter_first - s).abs() < 1e-5
                    && (p.parameter_second - t).abs() < 1e-5
                    && p.contact == Contact::Transversal
            });
            assert!(found, "{what}");
        }
    }
    assert!(judged > 200 && crossings > 400, "{judged} {crossings}");
}

#[test]
fn moving_splines_and_the_surface_moves_the_result() {
    let mut random = Random(367);
    let mut points = 0;
    for case in 0..200 {
        let on = world(&mut random);
        let turn = random.between(0.2, TAU - 0.2);
        let (sin, cos) = turn.sin_cos();
        let x = on.x_axis() * cos + on.y_axis() * sin;
        let middle = out(on, [6.0, random.between(-1.0, 1.0), 0.0]);
        let across = Frame::new(middle, on.z_axis(), x, tol()).unwrap();
        let (a, b) = (drawn(&mut random), drawn(&mut random));
        let from = |frame: Frame, curve: &NurbsCurve, back: f64| {
            let points = curve.control_points().iter();
            let points = points.map(|p| out(frame, [p.x - back, p.y, 0.0]));
            let weights = curve.weights().to_vec();
            NurbsCurve::new(curve.knots().clone(), points.collect(), weights).unwrap()
        };
        let (a, b) = (from(on, &a, 0.0), from(across, &b, 6.0));
        let by = RigidTransform::new(world(&mut random));
        let plane = plane_of(on);
        let before = solve(&a, &b, &plane, tol());
        let (c, d) = (a.moved(&by).unwrap(), b.moved(&by).unwrap());
        let moved = solve(&*c, &*d, &*plane.moved(&by).unwrap(), tol());
        points += before.points().len();
        let stay = |t: f64| t;
        assert!(
            agree(&moved, &before, [&stay, &stay], [&a, &b], 1e-5),
            "case {case}: {before:?} {moved:?}"
        );
    }
    assert!(points > 100, "{points}");
}
