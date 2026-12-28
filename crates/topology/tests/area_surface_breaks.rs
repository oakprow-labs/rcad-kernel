//! The area and the volume contribution of a flat face whose p-curves meet the
//! `v` breaks of its surface: at the end of one of the equal steps the
//! breaks are looked for in, beside one, and at the ends of a p-curve.
//! Written before the code.
//!
//! Every face has straight sides or parabolas between the same creases, so its
//! area is in closed form.

use crate::collapsed_bodies::{Pcurve, clamped, face, line2, path, tol, twin};
use geometry::{ParameterRange, Point2, Point3, Surface};
use nurbs::{NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, IdSource, MeasureOptions};
use std::sync::Arc;

/// The height of every face above the origin, so that its volume contribution
/// is `HEIGHT / 3` of its area.
const HEIGHT: f64 = 3.0;

/// The unit square as `(u, y(v))`, where `y` is 0 at 0, 1 at 1, and bends at
/// each `[v, y]` of `creases`.
struct Creased<'a>(&'a [[f64; 2]]);

impl Creased<'_> {
    fn y(&self, v: f64) -> f64 {
        let mut from = [0.0, 0.0];
        for &to in self.0.iter().chain(&[[1.0, 1.0]]) {
            if v <= to[0] {
                return from[1] + (to[1] - from[1]) * (v - from[0]) / (to[0] - from[0]);
            }
            from = to;
        }
        1.0
    }

    /// The integral of `y` from 0 to `v`.
    fn below(&self, v: f64) -> f64 {
        let bends = self.0.iter().map(|c| c[0]).filter(|&at| at < v);
        let at: Vec<f64> = [0.0].into_iter().chain(bends).chain([v]).collect();
        at.windows(2)
            .map(|w| (w[1] - w[0]) * (self.y(w[0]) + self.y(w[1])) / 2.0)
            .sum()
    }

    fn surface(&self) -> Arc<dyn Surface + Send + Sync> {
        let knots: Vec<f64> = self.0.iter().map(|c| c[0]).collect();
        let rows = || [0.0].into_iter().chain(self.0.iter().map(|c| c[1]));
        let net: Vec<Point3> = [0.0, 1.0]
            .into_iter()
            .flat_map(|u| rows().chain([1.0]).map(move |y| Point3::new(u, y, HEIGHT)))
            .collect();
        let weights = vec![1.0; net.len()];
        let surface = NurbsSurface::new(clamped(1, &[]), clamped(1, &knots), net, weights);
        Arc::new(surface.unwrap())
    }

    /// A sheet of one face bounded by `sides`, end to end. The measures read
    /// the p-curves alone, so each edge has the chord of its side for a curve.
    fn body(&self, sides: &[Pcurve]) -> Body {
        let start = |side: &Pcurve| {
            let p = side.evaluate(side.domain().start()).unwrap();
            Point3::new(p.u, self.y(p.v), HEIGHT)
        };
        let edge = |i: usize| {
            let ends = vec![start(&sides[i]), start(&sides[(i + 1) % sides.len()])];
            EdgeGeometry {
                curve: Arc::new(NurbsCurve::new(clamped(1, &[]), ends, vec![1.0; 2]).unwrap()),
                along: sides[i].clone(),
                against: sides[i].clone(),
            }
        };
        let mut body = Body::new(IdSource::new());
        let outer = body
            .make_vertex_face_shell(start(&sides[0]), self.surface())
            .unwrap();
        let first = body
            .make_edge_vertex(Corner::LoneVertex(outer), start(&sides[1]), edge(0))
            .unwrap();
        let mut last = Corner::Before(twin(&body, first));
        for i in 1..sides.len() - 1 {
            let made = body
                .make_edge_vertex(last, start(&sides[i + 1]), edge(i))
                .unwrap();
            last = Corner::Before(twin(&body, made));
        }
        body.make_edge_face(last, Corner::Before(first), edge(sides.len() - 1), None)
            .unwrap();
        let behind = face(&body, twin(&body, first));
        body.remove_face(behind).unwrap();
        body.set_kind(BodyKind::Sheet);
        body
    }
}

/// The path from `a` to `b` over `[from, to]`.
fn side_over([from, to]: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Pcurve {
    let speed = [0, 1].map(|k| (b[k] - a[k]) / (to - from));
    let origin = [0, 1].map(|k| a[k] - speed[k] * from);
    line2(origin, speed, ParameterRange::new(from, to).unwrap())
}

fn spline(degree: usize, interior: &[f64], points: &[[f64; 2]]) -> Pcurve {
    let points: Vec<_> = points.iter().map(|&[u, v]| Point2::new(u, v)).collect();
    let weights = vec![1.0; points.len()];
    Arc::new(NurbsCurve2::new(clamped(degree, interior), points, weights).unwrap())
}

/// The rectangle over `u` in `[0, 1]` and `v` in `[low, high]`, whose right
/// side is `right`.
fn rectangle(low: f64, high: f64, right: Pcurve) -> [Pcurve; 4] {
    [
        path([0.0, low], [1.0, low]),
        right,
        path([1.0, high], [0.0, high]),
        path([0.0, high], [0.0, low]),
    ]
}

fn options(target: f64) -> MeasureOptions {
    MeasureOptions::default()
        .with_error(target)
        .with_max_points(128)
}

/// Measures the face to 1e-12, as it is and inverted.
fn assert_measures(creased: &Creased, sides: &[Pcurve], area: f64, what: &str) {
    let mut body = creased.body(sides);
    for sign in [1.0, -1.0] {
        let (face, _) = body.faces().iter().next().unwrap();
        for (measured, exact) in [
            (body.face_area(face, &options(1e-12)), area),
            (
                body.face_volume(face, &options(1e-12)),
                sign * area * HEIGHT / 3.0,
            ),
        ] {
            let measured = measured.unwrap_or_else(|e| panic!("{what}: {e:?}, exact {exact}"));
            let off = (measured.value() - exact).abs();
            assert!(
                off <= measured.error(),
                "{what}: off by {off}, {measured:?}"
            );
        }
        body.invert().unwrap();
    }
}

/// `x`, the number just under it and the one just over.
fn around(x: f64) -> [f64; 3] {
    [x.next_down(), x, x.next_up()]
}

#[test]
fn the_faces_built_here_are_sound() {
    let creased = Creased(&[[0.25, 0.5]]);
    let body = creased.body(&rectangle(0.0, 0.25, path([1.0, 0.0], [1.0, 0.25])));
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(body.validate_geometry(tol()), Ok(()));
}

#[test]
fn a_break_at_or_beside_the_end_of_a_step_splits_the_side() {
    for step in 1..16 {
        let end = f64::from(step) / 16.0;
        let beside = [end - 1e-9, end + 1e-9];
        for at in around(end).into_iter().chain(beside) {
            let creased = Creased(&[[at, 0.7]]);
            let sides = rectangle(0.0, 1.0, path([1.0, 0.0], [1.0, 1.0]));
            assert_measures(&creased, &sides, 1.0, &format!("break at {at}"));
        }
    }
}

#[test]
fn a_side_that_crosses_two_breaks_at_the_ends_of_steps_has_its_area() {
    for creases in [
        [[0.25, 0.5], [0.5, 0.6]],
        [[0.25, 0.1], [0.3125, 0.6]],
        [[0.3, 0.1], [0.5, 0.6]],
    ] {
        let creased = Creased(&creases);
        let slanted = [
            path([0.0, 0.0], [1.0, 0.0]),
            path([1.0, 0.0], [0.5, 1.0]),
            path([0.5, 1.0], [0.0, 1.0]),
            path([0.0, 1.0], [0.0, 0.0]),
        ];
        // The right side is at `u = 1 - v / 2`, so by parts the area is half
        // of `y(1)` and half of the integral of `y`.
        let area = 0.5 + creased.below(1.0) / 2.0;
        assert_measures(&creased, &slanted, area, &format!("{creases:?}"));
    }
}

/// Nearly all of the face between two breaks a step or two apart. The first
/// counts of points can agree with each other and miss it, so an area far too
/// small was returned with an error of 1e-15.
#[test]
fn an_accepted_error_covers_the_true_one() {
    for [low, high] in [
        [0.25, 0.3125],
        [0.5, 0.5625],
        [0.8125, 0.875],
        [0.4375, 0.5625],
    ] {
        let creased = Creased(&[[low, 0.1 * low], [high, 1.0 - 0.1 * (1.0 - high)]]);
        let body = creased.body(&rectangle(0.0, 1.0, path([1.0, 0.0], [1.0, 1.0])));
        let (face, _) = body.faces().iter().next().unwrap();
        for target in [1e-3, 1e-6] {
            let measured = body.face_area(face, &options(target)).unwrap();
            let off = (measured.value() - 1.0).abs();
            let what = format!("breaks at {low} and {high}, target {target}");
            assert!(
                off <= measured.error(),
                "{what}: off by {off}, {measured:?}"
            );
        }
    }
}

#[test]
fn a_break_that_rounding_moves_off_the_end_of_a_step_splits_the_side() {
    for [from, to] in [[0.0, 1.0], [0.1, 0.7], [-1.0, 0.1], [2.0, 9.3]] {
        let right = side_over([from, to], [1.0, 0.0], [1.0, 1.0]);
        for step in 1..16 {
            let t = from + (to - from) * f64::from(step) / 16.0;
            for at in around(right.evaluate(t).unwrap().v) {
                let creased = Creased(&[[at, 0.2]]);
                let sides = rectangle(0.0, 1.0, right.clone());
                let what = format!("[{from}, {to}], step {step}, break at {at}");
                let end = right.evaluate(to).unwrap().v.min(1.0);
                let start = right.evaluate(from).unwrap().v.max(0.0);
                let area = creased.y(end) - creased.y(start);
                assert_measures(&creased, &sides, area, &what);
            }
        }
    }
}

#[test]
fn a_break_at_or_beside_an_end_of_the_side_leaves_its_area() {
    for at in around(0.25) {
        let creased = Creased(&[[at, 0.6]]);
        for [low, high] in [[0.25, 1.0], [0.0, 0.25]] {
            let area = creased.y(high) - creased.y(low);
            for right in [
                path([1.0, low], [1.0, high]),
                side_over([-1.0, 0.1], [1.0, low], [1.0, high]),
            ] {
                let sides = rectangle(low, high, right);
                let what = format!("[{low}, {high}], break at {at}");
                assert_measures(&creased, &sides, area, &what);
            }
        }
    }
}

#[test]
fn a_side_that_lies_on_the_break_for_a_while_has_its_area() {
    for at in around(0.25).into_iter().chain([0.3]) {
        let creased = Creased(&[[at, 0.6]]);
        // Up the right to `level`, along it to the middle, and on up.
        for (interior, level) in [([0.25, 0.5], 0.25), ([0.3, 0.55], at)] {
            let step = [[1.0, 0.0], [1.0, level], [0.5, level], [0.5, 1.0]];
            let sides = [
                path([0.0, 0.0], [1.0, 0.0]),
                spline(1, &interior, &step),
                path([0.5, 1.0], [0.0, 1.0]),
                path([0.0, 1.0], [0.0, 0.0]),
            ];
            let area = 0.5 + creased.y(level) / 2.0;
            let what = format!("break at {at}, on {level}, knots {interior:?}");
            assert_measures(&creased, &sides, area, &what);
        }
    }
}

/// A side that reaches `v = 0.25` at `t = 1 / 4`, the end of a step, and turns
/// back: `v = 0.25 + bend (t - 1 / 4)^2`.
#[test]
fn a_side_that_touches_the_break_and_turns_back_has_its_area() {
    for at in around(0.25) {
        let creased = Creased(&[[at, 0.6]]);
        for bend in [1.0, -0.25] {
            let v = |t: f64| 0.25 + bend * (t - 0.25) * (t - 0.25);
            let middle = 0.25 + bend * (0.0625 - 0.25);
            let parabola = spline(2, &[], &[[0.0, v(0.0)], [0.5, middle], [1.0, v(1.0)]]);
            let sides = [
                parabola,
                path([1.0, v(1.0)], [1.0, 1.0]),
                path([1.0, 1.0], [0.0, 1.0]),
                path([0.0, 1.0], [0.0, v(0.0)]),
            ];
            // `v` stays on one side of the break, where `y` is linear in it,
            // so the mean of `y` is `y` at the mean of `v`.
            let mean = 0.25 + bend * (0.75f64.powi(3) + 0.25f64.powi(3)) / 3.0;
            let what = format!("break at {at}, bend {bend}");
            assert_measures(&creased, &sides, 1.0 - creased.y(mean), &what);
        }
    }
}

/// A parabola through the break at two neighbouring ends of steps, and at one
/// end of a step and one place inside another.
#[test]
fn a_side_that_crosses_the_break_twice_has_its_area() {
    for [first, second] in [[0.25, 0.3125], [0.25, 0.75], [0.25, 0.6], [0.3, 0.5]] {
        let creased = Creased(&[[0.25, 0.6]]);
        // v = 1 / 4 + (t - first) (t - second), as a Bezier curve.
        let product = first * second;
        let v = [
            0.25 + product,
            0.25 + product - (first + second) / 2.0,
            0.25 + (1.0 - first) * (1.0 - second),
        ];
        let sides = [
            spline(2, &[], &[[0.0, v[0]], [0.5, v[1]], [1.0, v[2]]]),
            path([1.0, v[2]], [1.0, 1.0]),
            path([1.0, 1.0], [0.0, 1.0]),
            path([0.0, 1.0], [0.0, v[0]]),
        ];
        // `y` is `y(1 / 4)` plus a slope times `v - 1 / 4`, whose integral
        // between the crossings is `-(second - first)^3 / 6`.
        let (under, over) = (0.6 / 0.25, 0.4 / 0.75);
        let dip = -(second - first).powi(3) / 6.0;
        let whole = 1.0 / 3.0 - (first + second) / 2.0 + product;
        let below = 0.6 + over * (whole - dip) + under * dip;
        let what = format!("crossings at {first} and {second}");
        assert_measures(&creased, &sides, 1.0 - below, &what);
    }
}
