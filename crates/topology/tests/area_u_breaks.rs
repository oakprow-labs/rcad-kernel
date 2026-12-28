//! The area and the volume contribution of a face whose p-curves meet the `u`
//! breaks of its surface: crossing them at a slant, at or beside the end of
//! one of the equal steps the breaks are looked for in, and lying along one.
//! Written before the code.
//!
//! Every surface is made of polynomial pieces, so every measure is in closed
//! form.

use crate::collapsed_bodies::{Pcurve, clamped, face, line2, mark, next, path, tol, twin};
use geometry::{
    BoundingBox, GeometryError, ParameterRange, Point2, Point3, RigidTransform, Surface,
    SurfaceDerivatives, Vector3,
};
use nurbs::{NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_topology::{
    Body, BodyKind, Corner, EdgeGeometry, FaceGeometry, HalfEdge, Handle, IdSource, MeasureOptions,
};
use std::any::Any;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

/// The height of every flat face above the origin, so that its volume
/// contribution is `HEIGHT / 3` of its area.
pub const HEIGHT: f64 = 3.0;

pub type Shape = Arc<dyn Surface + Send + Sync>;

/// A continuous function on `[0, 1]`, of one degree between its `breaks`. The
/// values are the Bézier ones of each piece, which shares its last with the
/// first of the next.
pub struct Pieces {
    pub degree: usize,
    pub breaks: Vec<f64>,
    pub values: Vec<f64>,
}

impl Pieces {
    /// Linear from `(0, 0)` to `(1, 1)` through each of `bends`.
    pub fn linear(bends: &[[f64; 2]]) -> Self {
        let inner = bends.iter().map(|b| b[1]);
        Self {
            degree: 1,
            breaks: bends.iter().map(|b| b[0]).collect(),
            values: [0.0].into_iter().chain(inner).chain([1.0]).collect(),
        }
    }

    /// `f`, which is a polynomial of degree 2 at most between the breaks.
    pub fn quadratic(breaks: &[f64], f: impl Fn(f64) -> f64) -> Self {
        let mut values = vec![f(0.0)];
        for [a, b] in pieces(breaks) {
            let middle = 2.0 * f((a + b) / 2.0) - (f(a) + f(b)) / 2.0;
            values.extend([middle, f(b)]);
        }
        Self {
            degree: 2,
            breaks: breaks.to_vec(),
            values,
        }
    }

    /// The value at `t` of a linear one.
    pub fn at(&self, t: f64) -> f64 {
        let i = self.breaks.iter().filter(|&&b| b < t).count();
        let [a, b] = pieces(&self.breaks)[i];
        self.values[i] + (self.values[i + 1] - self.values[i]) * (t - a) / (b - a)
    }

    /// The integral of a linear one from 0 to `t`.
    fn below(&self, t: f64) -> f64 {
        let inside: Vec<f64> = self.breaks.iter().copied().filter(|&b| b < t).collect();
        let ends = [0.0].iter().chain(&inside).chain([&t]);
        let ends: Vec<f64> = ends.copied().collect();
        ends.windows(2)
            .map(|w| (w[1] - w[0]) * (self.at(w[0]) + self.at(w[1])) / 2.0)
            .sum()
    }
}

/// The intervals that `breaks` cut `[0, 1]` into.
fn pieces(breaks: &[f64]) -> Vec<[f64; 2]> {
    let ends: Vec<f64> = [&[0.0], breaks, &[1.0]].concat();
    ends.windows(2).map(|w| [w[0], w[1]]).collect()
}

/// The surface with the knots of `u` and `v`, and the control point `at(i, j)`.
fn spline_surface(u: &Pieces, v: &Pieces, at: impl Fn(usize, usize) -> [f64; 3]) -> Shape {
    let [us, vs] = [u, v].map(|p| {
        let repeated = p.breaks.iter().flat_map(|&b| vec![b; p.degree]);
        clamped(p.degree, &repeated.collect::<Vec<_>>())
    });
    let net = (0..u.values.len()).flat_map(|i| (0..v.values.len()).map(move |j| (i, j)));
    let net: Vec<_> = net
        .map(|(i, j)| at(i, j))
        .map(|[x, y, z]| Point3::new(x, y, z))
        .collect();
    let weights = vec![1.0; net.len()];
    Arc::new(NurbsSurface::new(us, vs, net, weights).unwrap())
}

/// The flat surface `(x(u), y(v), HEIGHT)`.
pub fn flat(x: &Pieces, y: &Pieces) -> Shape {
    spline_surface(x, y, |i, j| [x.values[i], y.values[j], HEIGHT])
}

/// The flat surface `(x(u), v, HEIGHT)`.
fn bent(x: &Pieces) -> Shape {
    flat(x, &Pieces::linear(&[]))
}

/// The image of a straight side, in quadratic pieces between the surface's
/// breaks. Of any other side only the ends are right, and it is over `[0, 1]`
/// however far the side's range goes. Both are enough for the measures: they
/// read the p-curves alone.
fn image(surface: &Shape, side: &Pcurve) -> NurbsCurve {
    let end = side.domain().end();
    let on = |t: f64| {
        let p = side.evaluate(end * t).unwrap();
        surface.evaluate(p.u, p.v).unwrap()
    };
    let [a, b] = [0.0, 1.0].map(|t| side.evaluate(end * t).unwrap());
    let at_u = surface.u_breaks().into_iter();
    let at_u = at_u.map(|level| (level - a.u) / (b.u - a.u));
    let at_v = surface.v_breaks().into_iter();
    let at_v = at_v.map(|level| (level - a.v) / (b.v - a.v));
    let mut cuts: Vec<f64> = at_u
        .chain(at_v)
        .filter(|t| (1e-9..=1.0 - 1e-9).contains(t))
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|b, a| *b - *a < 1e-9);
    let mut points = vec![on(0.0)];
    for [a, b] in pieces(&cuts) {
        let [p, m, q] = [a, (a + b) / 2.0, b].map(on);
        let middle = |p: f64, m: f64, q: f64| 2.0 * m - (p + q) / 2.0;
        points.push(Point3::new(
            middle(p.x, m.x, q.x),
            middle(p.y, m.y, q.y),
            middle(p.z, m.z, q.z),
        ));
        points.push(q);
    }
    let knots: Vec<f64> = cuts.iter().flat_map(|&t| [t; 2]).collect();
    let weights = vec![1.0; points.len()];
    NurbsCurve::new(clamped(2, &knots), points, weights).unwrap()
}

/// The solid between `surface` and `behind`, a face on each bounded by the
/// same edges: by `sides`, end to end, on the one, and by the second list on
/// the other. Also returns the halfedge along the first side.
pub fn between(
    (surface, sides): (&Shape, &[Pcurve]),
    (behind, theirs): (&Shape, &[Pcurve]),
) -> (Body, Handle<HalfEdge>) {
    let start = |i: usize| {
        let p = sides[i % sides.len()].evaluate(0.0).unwrap();
        surface.evaluate(p.u, p.v).unwrap()
    };
    let edge = |i: usize| EdgeGeometry {
        curve: Arc::new(image(surface, &sides[i])),
        along: sides[i].clone(),
        against: theirs[i].clone(),
    };
    let last = sides.len() - 1;
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(start(0), behind.clone())
        .unwrap();
    let first = body
        .make_edge_vertex(Corner::LoneVertex(outer), start(1), edge(0))
        .unwrap();
    let mut corner = Corner::Before(twin(&body, first));
    for i in 1..last {
        let made = body
            .make_edge_vertex(corner, start(i + 1), edge(i))
            .unwrap();
        corner = Corner::Before(twin(&body, made));
    }
    let front = FaceGeometry {
        surface: surface.clone(),
        pcurves: sides[..last].to_vec(),
    };
    body.make_edge_face(corner, Corner::Before(first), edge(last), Some(front))
        .unwrap();
    (body, first)
}

/// A sheet of one face on `surface`, bounded by `sides` end to end.
pub fn sheet(surface: &Shape, sides: &[Pcurve]) -> (Body, Handle<HalfEdge>) {
    let (mut body, first) = between((surface, sides), (surface, sides));
    let behind = face(&body, twin(&body, first));
    body.remove_face(behind).unwrap();
    body.set_kind(BodyKind::Sheet);
    (body, first)
}

/// The straight sides of the polygon through these corners.
pub fn polygon(corners: &[[f64; 2]]) -> Vec<Pcurve> {
    let next = corners.iter().cycle().skip(1);
    corners
        .iter()
        .zip(next)
        .map(|(&a, &b)| path(a, b))
        .collect()
}

/// The part of the domain where `u + v <= 1`, whose long side has `u = 1 - v`.
fn triangle() -> Vec<Pcurve> {
    polygon(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
}

pub fn spline(degree: usize, interior: &[f64], points: &[[f64; 2]]) -> Pcurve {
    let points: Vec<_> = points.iter().map(|&[u, v]| Point2::new(u, v)).collect();
    let weights = vec![1.0; points.len()];
    Arc::new(NurbsCurve2::new(clamped(degree, interior), points, weights).unwrap())
}

/// The part of the domain left of `right`, which runs from `v = 0` to `v = 1`.
fn left_of(right: Pcurve) -> Vec<Pcurve> {
    let [foot, top] = [0.0, 1.0].map(|t| right.evaluate(t).unwrap().u);
    vec![
        path([0.0, 0.0], [foot, 0.0]),
        right,
        path([top, 1.0], [0.0, 1.0]),
        path([0.0, 1.0], [0.0, 0.0]),
    ]
}

pub fn options(target: f64) -> MeasureOptions {
    MeasureOptions::default()
        .with_error(target)
        .with_max_points(128)
}

/// Measures the one face of a sheet to `target`, as it is and inverted: the
/// face, and the sheet and its shell, whose areas are the face's.
pub fn assert_measures(sheet: &Body, target: f64, [area, volume]: [f64; 2], what: &str) {
    let mut body = sheet.duplicate();
    let options = options(target);
    for sign in [1.0, -1.0] {
        let (face, _) = body.faces().iter().next().unwrap();
        let (shell, _) = body.shells().iter().next().unwrap();
        for (measured, exact) in [
            (body.face_area(face, &options), area),
            (body.shell_area(shell, &options), area),
            (body.area(&options), area),
            (body.face_volume(face, &options), sign * volume),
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

fn assert_flat(surface: &Shape, sides: &[Pcurve], area: f64, what: &str) {
    let (body, _) = sheet(surface, sides);
    assert_measures(&body, 1e-12, [area, area * HEIGHT / 3.0], what);
}

fn assert_sound(body: &Body) {
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(body.validate_geometry(tol()), Ok(()));
}

/// `x`, the number just under it and the one just over.
pub fn around(x: f64) -> [f64; 3] {
    [x.next_down(), x, x.next_up()]
}

/// Slow, then fast between two breaks a step apart, then slow. The counts of
/// points agree with each other on a side that is not cut at the breaks, so an
/// area of 0.5 was returned with an error of 3.0e-15.
const STEEP: [[f64; 2]; 2] = [[0.5, 0.05], [0.5625, 0.95625]];

#[test]
fn a_side_that_slants_across_a_steep_strip_has_its_area() {
    let (body, _) = sheet(&bent(&Pieces::linear(&STEEP)), &triangle());
    assert_sound(&body);
    for target in [1e-3, 1e-6, 1e-12] {
        let exact = [0.471875, 0.471875 * HEIGHT / 3.0];
        assert_measures(&body, target, exact, &format!("target {target}"));
    }
}

/// `v` rises by 2^-60 for each unit of the long side's parameter, and a side is
/// skipped only where `v` does not change at all.
#[test]
fn a_side_over_a_long_parameter_range_has_its_area() {
    let long = 2.0f64.powi(60);
    let range = ParameterRange::new(0.0, long).unwrap();
    let sides = [
        line2([0.0, 0.0], [1.0 / long, 0.0], range),
        line2([1.0, 0.0], [-1.0 / long, 1.0 / long], range),
        line2([0.0, 1.0], [0.0, -1.0 / long], range),
    ];
    let surface = bent(&Pieces::linear(&STEEP));
    assert_flat(&surface, &sides, 0.471875, "long range");
}

#[test]
fn a_break_at_or_beside_the_end_of_a_step_splits_the_side() {
    for step in 1..16 {
        let end = f64::from(step) / 16.0;
        let beside = [end - 1e-9, end + 1e-9];
        for at in around(end).into_iter().chain(beside) {
            let x = Pieces::linear(&[[at, 0.7]]);
            let what = format!("break at {at}");
            assert_flat(&bent(&x), &triangle(), x.below(1.0), &what);
        }
    }
}

#[test]
fn a_side_along_the_break_leaves_the_area_of_its_side_of_it() {
    for at in around(0.25) {
        let x = Pieces::linear(&[[at, 0.6]]);
        let left = left_of(path([0.25, 0.0], [0.25, 1.0]));
        assert_flat(
            &bent(&x),
            &left,
            x.at(0.25),
            &format!("break at {at}, left"),
        );
        let right = polygon(&[[0.25, 0.0], [1.0, 0.0], [1.0, 1.0], [0.25, 1.0]]);
        let area = 1.0 - x.at(0.25);
        assert_flat(&bent(&x), &right, area, &format!("break at {at}, right"));
    }
}

#[test]
fn a_side_that_lies_on_the_break_for_a_while_has_its_area() {
    for at in around(0.25).into_iter().chain([0.3]) {
        let x = Pieces::linear(&[[at, 0.6]]);
        let mean = |a: f64, b: f64| (x.below(b) - x.below(a)) / (b - a);
        // Back to `level` while `v` goes to 1 / 4, up along it to 1 / 2, and
        // on to `u = 0`.
        for (interior, level) in [([0.25, 0.5], 0.25), ([0.3, 0.55], at)] {
            let corners = [[1.0, 0.0], [level, 0.25], [level, 0.5], [0.0, 1.0]];
            let sides = [
                path([0.0, 0.0], [1.0, 0.0]),
                spline(1, &interior, &corners),
                path([0.0, 1.0], [0.0, 0.0]),
            ];
            let area = (mean(level, 1.0) + x.at(level)) / 4.0 + mean(0.0, level) / 2.0;
            let what = format!("break at {at}, on {level}, knots {interior:?}");
            assert_flat(&bent(&x), &sides, area, &what);
        }
    }
}

#[test]
fn a_side_through_the_crossing_of_a_u_and_a_v_break_has_its_area() {
    // The long side is at `u = b` where it is at `v = 1 - b`.
    for b in [0.25, 0.3, 0.5, 0.8125] {
        for (u, v) in around(b).into_iter().zip(around(1.0 - b)).chain([
            (b.next_down(), (1.0 - b).next_up()),
            (b.next_up(), (1.0 - b).next_down()),
        ]) {
            let x = Pieces::linear(&[[u, 0.6]]);
            let y = Pieces::linear(&[[v, 0.3]]);
            // `x` integrated against `y`, whose slope changes at the crossing.
            let first = 0.3 / (1.0 - b) * (x.below(1.0) - x.below(b));
            let area = first + 0.7 / b * x.below(b);
            let what = format!("breaks at u = {u} and v = {v}");
            assert_flat(&flat(&x, &y), &triangle(), area, &what);
            // Again with a corner of the face there.
            let corners = [[0.0, 0.0], [1.0, 0.0], [b, 1.0 - b], [0.0, 1.0]];
            let what = format!("{what}, corner");
            assert_flat(&flat(&x, &y), &polygon(&corners), area, &what);
        }
    }
}

/// `u = 1 / 4 + bend (t - 1 / 4)^2`, which reaches 1 / 4 at the end of a step.
#[test]
fn a_side_that_touches_the_break_and_turns_back_has_its_area() {
    for at in around(0.25) {
        let x = Pieces::linear(&[[at, 0.6]]);
        for bend in [1.0, -0.25] {
            let u = |t: f64| 0.25 + bend * (t - 0.25) * (t - 0.25);
            let middle = 0.25 + bend * (0.0625 - 0.25);
            let right = spline(2, &[], &[[u(0.0), 0.0], [middle, 0.5], [u(1.0), 1.0]]);
            // `u` stays on one side of the break, where `x` is linear in it.
            let mean = 0.25 + bend * (0.75f64.powi(3) + 0.25f64.powi(3)) / 3.0;
            let what = format!("break at {at}, bend {bend}");
            assert_flat(&bent(&x), &left_of(right), x.at(mean), &what);
        }
    }
}

#[test]
fn a_side_that_crosses_the_break_twice_has_its_area() {
    let x = Pieces::linear(&[[0.25, 0.6]]);
    for [first, second] in [[0.25, 0.3125], [0.25, 0.75], [0.25, 0.6], [0.3, 0.5]] {
        // u = 1 / 4 + (t - first) (t - second), as a Bézier curve.
        let product = first * second;
        let u = [
            0.25 + product,
            0.25 + product - (first + second) / 2.0,
            0.25 + (1.0 - first) * (1.0 - second),
        ];
        let right = spline(2, &[], &[[u[0], 0.0], [u[1], 0.5], [u[2], 1.0]]);
        // `x` is 0.6 plus a slope times `u - 1 / 4`, whose integral between
        // the crossings is `-(second - first)^3 / 6`.
        let (under, over) = (0.6 / 0.25, 0.4 / 0.75);
        let dip = -(second - first).powi(3) / 6.0;
        let whole = 1.0 / 3.0 - (first + second) / 2.0 + product;
        let area = 0.6 + over * (whole - dip) + under * dip;
        let what = format!("crossings at {first} and {second}");
        assert_flat(&bent(&x), &left_of(right), area, &what);
    }
}

/// Up at a slope of 3 / 4 as far as `u = 1 / 2` and level from there, so that
/// the lengths of `S_u` are 5 / 4 and 1.
#[test]
fn a_face_folded_along_the_break_has_its_area() {
    let (z, v) = (Pieces::linear(&[[0.5, 0.375]]), Pieces::linear(&[]));
    let roof = spline_surface(&z, &v, |i, j| {
        [[0.0, 0.5, 1.0][i], v.values[j], [3.0, 3.375, 3.375][i]]
    });
    let (body, _) = sheet(&roof, &triangle());
    assert_sound(&body);
    // `S · (S_u x S_v)` is `z - u dz/du`: 3 on the slope, 3.375 above it.
    let (slope, level) = (3.0 / 8.0, 1.0 / 8.0);
    let volume = (slope * 3.0 + level * 3.375) / 3.0;
    let exact = [slope * 1.25 + level, volume];
    assert_measures(&body, 1e-12, exact, "roof");
}

/// Under a flat face, a face through the same edges on a surface that sags by
/// `4 u v (1 - u - v)`, given with `u` and `v` exchanged: the breaks are in `u`
/// on the one and in `v` on the other.
#[test]
fn a_solid_whose_faces_slant_across_the_breaks_has_its_volume() {
    let x = Pieces::linear(&STEEP);
    let breaks = &x.breaks;
    let [sag, less] = [|u: f64| 4.0 * u * (1.0 - u), |u: f64| 4.0 * u];
    let [sag, less] = [sag, less].map(|f| Pieces::quadratic(breaks, f));
    let across = Pieces::quadratic(breaks, |u| x.at(u));
    let [v, squared] = [|v: f64| v, |v: f64| v * v].map(|f| Pieces::quadratic(&[], f));
    let under = spline_surface(&v, &across, |j, i| {
        let depth = sag.values[i] * v.values[j] - less.values[i] * squared.values[j];
        [across.values[i], v.values[j], HEIGHT - depth]
    });
    let theirs = polygon(&[[0.0, 0.0], [0.0, 1.0], [1.0, 0.0]]);
    let (mut body, _) = between((&bent(&x), &triangle()), (&under, &theirs));
    assert_sound(&body);
    // The integral of the depth over `v` is `2 u (1 - u)^3 / 3`, and that of
    // `u (1 - u)^3` is `w^5 / 5 - w^4 / 4` with `w = 1 - u`.
    let part = |u: f64| (1.0 - u).powi(5) / 5.0 - (1.0 - u).powi(4) / 4.0;
    let speeds = pieces(breaks).into_iter().zip(x.values.windows(2));
    let volume: f64 = speeds
        .map(|([a, b], x)| (x[1] - x[0]) / (b - a) * (part(b) - part(a)) * 2.0 / 3.0)
        .sum();
    for exact in [volume, -volume] {
        let (shell, _) = body.shells().iter().next().unwrap();
        for target in [1e-3, 1e-6, 1e-12] {
            for measured in [
                body.volume(&options(target)).unwrap(),
                body.shell_volume(shell, &options(target)).unwrap(),
            ] {
                let off = (measured.value() - exact).abs();
                assert!(off <= measured.error(), "off by {off}, {measured:?}");
            }
        }
        body.invert().unwrap();
    }
}

/// `((1 - u - v), (1 - u - v) k(u))`, which is one point all along the long
/// side of the triangle: the marker's path slants across the breaks.
#[test]
fn a_collapsed_side_that_slants_across_the_breaks_has_its_area() {
    let k = Pieces::linear(&STEEP);
    let rows = [0.0, 1.0].map(|v| {
        [
            Pieces::quadratic(&k.breaks, |u| 1.0 - u - v),
            Pieces::quadratic(&k.breaks, |u| (1.0 - u - v) * k.at(u)),
        ]
    });
    let fan = spline_surface(&rows[0][0], &Pieces::linear(&[]), |i, j| {
        let [x, y] = &rows[j];
        [x.values[i], y.values[i], HEIGHT]
    });
    let sides = [path([0.0, 0.0], [1.0, 0.0]), path([0.0, 1.0], [0.0, 0.0])];
    let (mut body, first) = sheet(&fan, &sides);
    let back = next(&body, first);
    mark(&mut body, back, path([1.0, 0.0], [0.0, 1.0]), false);
    assert_sound(&body);
    // `S_u x S_v` is `(1 - u - v) dk/du`.
    let speeds = pieces(&k.breaks).into_iter().zip(k.values.windows(2));
    let area: f64 = speeds
        .map(|([a, b], k)| {
            let cubes = (1.0 - a).powi(3) - (1.0 - b).powi(3);
            (k[1] - k[0]) / (b - a) * cubes / 6.0
        })
        .sum();
    assert_measures(&body, 1e-12, [area, area * HEIGHT / 3.0], "fan");
}

/// Once round a rectangular tube of sides 1 and 3 and height 2, from a slanted seam
/// back to it. The two sides along the seam are a turn apart in `u`, and each
/// crosses a break.
#[test]
fn a_face_round_a_tube_with_a_slanted_seam_has_its_area() {
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 3.0], [0.0, 3.0]];
    let u = Pieces {
        degree: 1,
        breaks: (1..8).map(|i| f64::from(i) / 8.0).collect(),
        values: vec![0.0; 9],
    };
    let tube = spline_surface(&u, &Pieces::linear(&[]), |i, j| {
        let [x, y] = corners[i % 4];
        [x, y, 2.0 * j as f64]
    });
    let round = [[0.0625, 0.0], [0.5625, 0.0], [0.6875, 1.0], [0.1875, 1.0]];
    let (body, _) = sheet(&tube, &polygon(&round));
    // The flux of `p / 3` through the walls is 2 / 3 of the volume inside.
    assert_measures(&body, 1e-12, [16.0, 4.0], "tube");
}

/// A surface that counts how often it is differentiated, and that does not
/// tell of its breaks if `hides` says so.
struct Probe {
    shape: Shape,
    hides: bool,
    calls: AtomicUsize,
}

impl Surface for Probe {
    fn u_domain(&self) -> ParameterRange {
        self.shape.u_domain()
    }

    fn v_domain(&self) -> ParameterRange {
        self.shape.v_domain()
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.shape.evaluate(u, v)
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.calls.fetch_add(1, Ordering::Relaxed);
        self.shape.derivatives(u, v, order)
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.shape.normal(u, v)
    }

    fn u_breaks(&self) -> Vec<f64> {
        if self.hides {
            Vec::new()
        } else {
            self.shape.u_breaks()
        }
    }

    fn v_breaks(&self) -> Vec<f64> {
        if self.hides {
            Vec::new()
        } else {
            self.shape.v_breaks()
        }
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.shape.bounding_box()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, transform: &RigidTransform) -> Result<Shape, GeometryError> {
        self.shape.moved(transform)
    }
}

/// The bits of the area and the volume contribution with their errors, and
/// how often the surface was differentiated for them.
pub fn measured_on(shape: Shape, hides: bool, sides: &[Pcurve]) -> ([u64; 4], usize) {
    let probe = Arc::new(Probe {
        shape,
        hides,
        calls: AtomicUsize::new(0),
    });
    let (body, first) = sheet(&(probe.clone() as Shape), sides);
    let on = face(&body, first);
    probe.calls.store(0, Ordering::Relaxed);
    let area = body.face_area(on, &options(1e-12)).unwrap();
    let volume = body.face_volume(on, &options(1e-12)).unwrap();
    let all = [area.value(), area.error(), volume.value(), volume.error()];
    (all.map(f64::to_bits), probe.calls.load(Ordering::Relaxed))
}

/// How a face bounded by `sides` measures on a surface with a `u` break at
/// `at`, and on one that does not tell of it.
fn told_and_hidden(at: f64, sides: &[Pcurve]) -> [([u64; 4], usize); 2] {
    let shape = bent(&Pieces::linear(&[[at, 0.7]]));
    [false, true].map(|hides| measured_on(shape.clone(), hides, sides))
}

#[test]
fn a_break_that_no_side_crosses_changes_no_bit_and_costs_nothing() {
    // The long side starts at `u = 1 / 2`.
    let sides = polygon(&[[0.0, 0.0], [0.5, 0.0], [0.0, 1.0]]);
    let [under, at, over] = around(0.5);
    for out_of_reach in [at, over, 0.75] {
        let [told, hidden] = told_and_hidden(out_of_reach, &sides);
        assert_eq!(told, hidden, "break at {out_of_reach}");
    }
    let [told, hidden] = told_and_hidden(under, &sides);
    assert!(told.1 > hidden.1, "{told:?}, {hidden:?}");
}

#[test]
fn a_straight_side_along_the_break_is_not_cut() {
    let sides = left_of(path([0.25, 0.0], [0.25, 1.0]));
    let [told, hidden] = told_and_hidden(0.25, &sides);
    assert_eq!(told, hidden);
}

/// Only the two upright sides are integrated along, with 4 points and then 8,
/// as many for each inner integral: one to `u = 0`, two to `u = 1`.
#[test]
fn a_side_at_constant_v_costs_nothing_where_it_crosses_the_breaks() {
    let shape = bent(&Pieces::linear(&[[0.5, 0.7]]));
    let sides = left_of(path([1.0, 0.0], [1.0, 1.0]));
    let (_, calls) = measured_on(shape, false, &sides);
    let each = (4 * 4 + 8 * 8) * (1 + 2);
    assert_eq!(calls, 2 * each, "an area and a volume");
}
