//! Shared by the `profile` tests (behaviour). Everything here builds input from
//! 2D coordinates in a known placement, so the expected plane, areas and
//! p-curves come from how the input was made, not from the profile code.
#![allow(dead_code)]

use geometry::{
    Circle, Curve, Frame, Line, ParameterRange, Plane, Point3, Surface, Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{Profile, ProfileCurve, ProfileEdge, ProfileLoop};
use std::f64::consts::{FRAC_PI_2, PI};

pub fn tol() -> Tolerance {
    Tolerance::default()
}

pub fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

pub fn dot(a: Vector3, b: Vector3) -> f64 {
    a.dot(b)
}

pub fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// A plane to build input in: `pt(u, v)` is `origin + u x + v y`.
#[derive(Clone, Copy)]
pub struct Place {
    pub frame: Frame,
}

pub fn place(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Place {
    Place {
        frame: Frame::new(
            Point3::new(origin[0], origin[1], origin[2]),
            Vector3::new(z[0], z[1], z[2]),
            Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
            tol(),
        )
        .unwrap(),
    }
}

impl Place {
    pub fn pt(&self, u: f64, v: f64) -> Point3 {
        self.frame.origin() + self.frame.x_axis() * u + self.frame.y_axis() * v
    }
    pub fn normal(&self) -> Vector3 {
        self.frame.z_axis()
    }
}

/// The world's XY plane.
pub fn place_xy() -> Place {
    place([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// A tilted plane whose normal has a positive largest component, origin far from 0
/// (all lengths scale with `k`).
pub fn place_tilted(k: f64) -> Place {
    place(
        [30.0 * k, -40.0 * k, 50.0 * k],
        [2.0, -1.0, 3.0],
        [1.0, 0.0, 0.0],
    )
}

/// A tilted plane whose normal has a negative largest component.
pub fn place_flipped(k: f64) -> Place {
    place(
        [-7.0 * k, 5.0 * k, 11.0 * k],
        [-1.5, 1.0, -3.0],
        [0.0, 1.0, 0.0],
    )
}

/// A tilted plane whose normal is mostly along x.
pub fn place_x(k: f64) -> Place {
    place([3.0 * k, 2.0 * k, -k], [4.0, -1.0, 1.0], [0.0, 0.0, 1.0])
}

/// The sign rule: the component of largest magnitude positive, the first of
/// x, y, z on a tie.
pub fn canonical(n: Vector3) -> Vector3 {
    let c = [n.x, n.y, n.z];
    let mut best = 0;
    for i in 1..3 {
        if c[i].abs() > c[best].abs() {
            best = i;
        }
    }
    if c[best] < 0.0 { n * -1.0 } else { n }
}

// ---------------------------------------------------------------- building

pub fn line(a: Point3, b: Point3) -> ProfileCurve {
    ProfileCurve::Line(Line::between(a, b, tol()).unwrap())
}

/// The closed polyline through `points` (2D, in `place`), counterclockwise
/// seen from the place's z if the points go that way.
pub fn poly(place: &Place, points: &[(f64, f64)]) -> Vec<ProfileCurve> {
    (0..points.len())
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % points.len()]);
            line(place.pt(a.0, a.1), place.pt(b.0, b.1))
        })
        .collect()
}

/// An arc of angles `a..b` about `centre`, counterclockwise about the place's
/// z, or about its opposite if `flip`.
pub fn arc(place: &Place, centre: (f64, f64), r: f64, a: f64, b: f64, flip: bool) -> ProfileCurve {
    let z = if flip {
        place.normal() * -1.0
    } else {
        place.normal()
    };
    let frame = Frame::new(place.pt(centre.0, centre.1), z, place.frame.x_axis(), tol()).unwrap();
    ProfileCurve::Circle(Circle::new(frame, r, range(a, b), tol()).unwrap())
}

pub fn full_circle(place: &Place, centre: (f64, f64), r: f64, flip: bool) -> ProfileCurve {
    arc(place, centre, r, 0.0, 2.0 * PI, flip)
}

/// A counterclockwise (about the place's z) rectangle `a` by `b`.
pub fn rect_ccw(place: &Place, a: f64, b: f64) -> Vec<ProfileCurve> {
    poly(place, &[(0.0, 0.0), (a, 0.0), (a, b), (0.0, b)])
}

/// A counterclockwise slot: two lines and two half circles; `l` between the
/// centres, radius `r`, area `2 r l + pi r^2`.
pub fn slot_ccw(place: &Place, l: f64, r: f64) -> Vec<ProfileCurve> {
    vec![
        line(place.pt(0.0, -r), place.pt(l, -r)),
        arc(place, (l, 0.0), r, -FRAC_PI_2, FRAC_PI_2, false),
        line(place.pt(l, r), place.pt(0.0, r)),
        arc(place, (0.0, 0.0), r, FRAC_PI_2, 3.0 * FRAC_PI_2, false),
    ]
}

/// A spline from 2D control points, clamped, with the given interior knots
/// (degree `d`, knots clamped by `d + 1` copies at each end of [0, 1]).
pub fn spline(place: &Place, d: usize, interior: &[f64], pts: &[(f64, f64)]) -> NurbsCurve {
    let mut knots = vec![0.0; d + 1];
    knots.extend_from_slice(interior);
    knots.extend(vec![1.0; d + 1]);
    NurbsCurve::new(
        KnotVector::new(d, knots).unwrap(),
        pts.iter().map(|&(u, v)| place.pt(u, v)).collect(),
        vec![1.0; pts.len()],
    )
    .unwrap()
}

/// A closed smooth cubic loop of 5 control points (first = last), C2 at its one
/// interior knot. Counterclockwise unless `ccw` is false. Size about `k`.
pub fn spline_loop(place: &Place, k: f64, ccw: bool) -> Vec<ProfileCurve> {
    let mut pts = vec![(0.0, 0.0), (4.0, 0.0), (5.0, 4.0), (1.0, 5.0), (0.0, 0.0)];
    for p in &mut pts {
        *p = (p.0 * k, p.1 * k);
    }
    if !ccw {
        pts.reverse();
    }
    vec![ProfileCurve::Spline(spline(place, 3, &[0.5], &pts))]
}

/// A degree-1 closed spline square of side `s` from `(0,0)`, one caller curve
/// with knots at the corners. Counterclockwise unless `ccw` is false.
pub fn spline_square(place: &Place, s: f64, ccw: bool) -> Vec<ProfileCurve> {
    let mut pts = [(0.0, 0.0), (s, 0.0), (s, s), (0.0, s), (0.0, 0.0)];
    if !ccw {
        pts.reverse();
    }
    let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
    vec![ProfileCurve::Spline(
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            pts.iter().map(|&(u, v)| place.pt(u, v)).collect(),
            vec![1.0; 5],
        )
        .unwrap(),
    )]
}

/// Line, curved quadratic spline, line: counterclockwise, size about `k`.
pub fn mixed_ccw(place: &Place, k: f64) -> Vec<ProfileCurve> {
    vec![
        line(place.pt(0.0, 0.0), place.pt(4.0 * k, 0.0)),
        ProfileCurve::Spline(spline(
            place,
            2,
            &[],
            &[(4.0 * k, 0.0), (6.0 * k, 2.0 * k), (4.0 * k, 4.0 * k)],
        )),
        line(place.pt(4.0 * k, 4.0 * k), place.pt(0.0, 0.0)),
    ]
}

/// The same curve run the other way (a new curve; the domain is not kept).
pub fn reverse_curve(c: &ProfileCurve) -> ProfileCurve {
    match c {
        ProfileCurve::Line(l) => {
            let d = l.domain();
            line(l.evaluate(d.end()).unwrap(), l.evaluate(d.start()).unwrap())
        }
        ProfileCurve::Circle(c) => {
            let d = c.domain();
            let f = Frame::new(
                c.frame().origin(),
                c.frame().z_axis() * -1.0,
                c.frame().x_axis(),
                tol(),
            )
            .unwrap();
            ProfileCurve::Circle(
                Circle::new(f, c.radius(), range(-d.end(), -d.start()), tol()).unwrap(),
            )
        }
        ProfileCurve::Spline(s) => ProfileCurve::Spline(s.reversed().unwrap()),
    }
}

/// The whole loop run the other way: order reversed, each curve reversed.
pub fn reverse_loop(curves: &[ProfileCurve]) -> Vec<ProfileCurve> {
    curves.iter().rev().map(reverse_curve).collect()
}

/// `curves` counterclockwise as built, or fully reversed.
pub fn wound(curves: Vec<ProfileCurve>, ccw: bool) -> Vec<ProfileCurve> {
    if ccw { curves } else { reverse_loop(&curves) }
}

// ---------------------------------------------------------------- reading

pub fn all_loops(p: &Profile) -> Vec<&ProfileLoop> {
    std::iter::once(p.outer()).chain(p.holes().iter()).collect()
}

/// `n + 1` parameters from the start to the end of `d`, both exact.
pub fn params(d: ParameterRange, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            if i == 0 {
                d.start()
            } else if i == n {
                d.end()
            } else {
                d.start() + d.length() * i as f64 / n as f64
            }
        })
        .collect()
}

/// The start of the control polygon the plane is found from: for a line its
/// start, for a circle the control points of `from_circle` without the last,
/// for a spline its control points without the last.
pub fn polygon_vertices(curves: &[ProfileCurve]) -> Vec<Point3> {
    let mut out = Vec::new();
    for c in curves {
        match c {
            ProfileCurve::Line(l) => out.push(l.evaluate(l.domain().start()).unwrap()),
            ProfileCurve::Circle(c) => {
                let s = NurbsCurve::from_circle(c).unwrap();
                let n = s.control_points().len();
                out.extend_from_slice(&s.control_points()[..n - 1]);
            }
            ProfileCurve::Spline(s) => {
                let n = s.control_points().len();
                out.extend_from_slice(&s.control_points()[..n - 1]);
            }
        }
    }
    out
}

pub fn mean(points: &[Point3]) -> Point3 {
    let (mut x, mut y, mut z) = (0.0, 0.0, 0.0);
    for p in points {
        x += p.x;
        y += p.y;
        z += p.z;
    }
    let n = points.len() as f64;
    Point3::new(x / n, y / n, z / n)
}

#[track_caller]
pub fn assert_close(a: f64, b: f64, e: f64, what: &str) {
    assert!((a - b).abs() <= e, "{what}: {a:e} vs {b:e}, allowed {e:e}");
}

#[track_caller]
pub fn assert_rel(a: f64, b: f64, rel: f64, what: &str) {
    assert!(
        (a - b).abs() <= rel * b.abs(),
        "{what}: {a:e} vs {b:e}, allowed relative {rel:e}"
    );
}

/// The profile's frame is the plane of `place` (up to the sign rule): its z is
/// parallel to the true normal (cross product at most `1e-14`) with the
/// canonical sign, its axes are orthonormal and right-handed, and its origin
/// is the mean of the control polygon's vertices of `curves`.
#[track_caller]
pub fn check_plane(profile: &Profile, place: &Place, curves: &[ProfileCurve], scale: f64) {
    let want = canonical(place.normal());
    let f = profile.frame();
    let z = f.z_axis();
    assert!(
        want.cross(z).length() < 1e-14,
        "normal {z:?} is not parallel to {want:?}"
    );
    assert!(
        dot(want, z) > 0.0,
        "normal {z:?} has the wrong sign, want {want:?}"
    );
    assert!(dot(f.x_axis(), z).abs() < 1e-14 && dot(f.y_axis(), z).abs() < 1e-14);
    assert!(dot(f.x_axis(), f.y_axis()).abs() < 1e-14);
    assert!((f.x_axis().length() - 1.0).abs() < 1e-14);
    assert!(f.x_axis().cross(f.y_axis()).cross(z).length() < 1e-14);
    assert!(dot(f.x_axis().cross(f.y_axis()), z) > 0.99);
    let o = mean(&polygon_vertices(curves));
    assert!(
        dist(f.origin(), o) <= 1e-13 * scale,
        "origin {:?} is not the vertex mean {o:?}",
        f.origin()
    );
}

/// The p-curve oracle: at 33 parameters of every edge of every loop (holes
/// included) the plane's point at the p-curve's value is within the curve
/// point's height out of the plane (plus, for a circle not in the plane, the
/// squash of the tilt) and rounding of the curve point.
#[track_caller]
pub fn check_pcurves(profile: &Profile, scale: f64) {
    let big = range(-1e9, 1e9);
    let plane = Plane::new(*profile.frame(), big, big, tol()).unwrap();
    let f = profile.frame();
    for (li, l) in all_loops(profile).into_iter().enumerate() {
        assert_eq!(l.edges().len(), l.sources().len());
        for (ei, e) in l.edges().iter().enumerate() {
            let c = e.curve();
            let pc = e.pcurve();
            assert_eq!(
                c.domain(),
                pc.domain(),
                "loop {li} edge {ei}: same parameter"
            );
            let extra = match e {
                ProfileEdge::Circle { curve, .. } => {
                    2.0 * curve.radius() * (1.0 - dot(curve.frame().z_axis(), f.z_axis()).abs())
                }
                _ => 0.0,
            };
            for t in params(c.domain(), 32) {
                let q = pc.evaluate(t).unwrap();
                let back = plane.evaluate(q.u, q.v).unwrap();
                let cp = c.evaluate(t).unwrap();
                let height = dot(cp - f.origin(), f.z_axis()).abs();
                let gap = dist(back, cp);
                assert!(
                    gap <= height + extra + 1e-13 * scale,
                    "loop {li} edge {ei} t={t}: gap {gap:e}, height {height:e}, extra {extra:e}"
                );
            }
        }
    }
}

/// Sorted distances between all pairs of the p-curve samples (the points at
/// eighths of every edge's domain) of all loops. Unchanged by a rigid motion,
/// a mirror, a cyclic rotation of a loop, and by reversing the edges.
pub fn signature(profile: &Profile) -> Vec<f64> {
    let mut pts = Vec::new();
    for l in all_loops(profile) {
        for e in l.edges() {
            let d = e.pcurve().domain();
            for t in params(d, 8) {
                let q = e.pcurve().evaluate(t).unwrap();
                pts.push((q.u, q.v));
            }
        }
    }
    let mut out = Vec::new();
    for i in 0..pts.len() {
        for j in 0..i {
            out.push(((pts[i].0 - pts[j].0).hypot(pts[i].1 - pts[j].1)).abs());
        }
    }
    out.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out
}

/// The 3D points at eighths of every edge of a loop.
pub fn loop_points(l: &ProfileLoop) -> Vec<Point3> {
    let mut pts = Vec::new();
    for e in l.edges() {
        for t in params(e.curve().domain(), 8) {
            pts.push(e.curve().evaluate(t).unwrap());
        }
    }
    pts
}

/// Whether `a` and `b` are the same set of points: each of `a` matches a
/// different one of `b` within `e`.
pub fn same_points(a: &[Point3], b: &[Point3], e: f64) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut free: Vec<Option<Point3>> = b.iter().copied().map(Some).collect();
    for p in a {
        match free
            .iter_mut()
            .find(|q| q.is_some_and(|q| dist(q, *p) <= e))
        {
            Some(slot) => *slot = None,
            None => return false,
        }
    }
    true
}

pub fn winding_of(e: &ProfileEdge) -> Winding {
    match e {
        ProfileEdge::Circle { pcurve, .. } => pcurve.winding(),
        other => panic!("not a circle edge: {:?}", other.curve().domain()),
    }
}

pub fn is_line(e: &ProfileEdge) -> bool {
    matches!(e, ProfileEdge::Line { .. })
}
pub fn is_circle(e: &ProfileEdge) -> bool {
    matches!(e, ProfileEdge::Circle { .. })
}
pub fn is_spline(e: &ProfileEdge) -> bool {
    matches!(e, ProfileEdge::Spline { .. })
}
