//! `pcurve_error_bound` where rounding is most of the error: shapes near the
//! world's origin that are described from far away, by a frame, a centre or a
//! parameter of about 1e6. Points and curves then come out small, from terms
//! that are not, and each evaluation is off by about 1e-10.
//!
//! Every shape is evaluated here in double-double arithmetic, about 32 digits,
//! from the library's stored `f64` data, so the true error is known to about
//! 1e-20. The bound must cover it, and also the error an `f64` evaluation
//! finds, which is what a check of the edge against its face measures.

use crate::support::Random;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point2, Point3, Surface,
    Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_fit::pcurve_error_bound;
use std::ops::{Add, Mul, Sub};

/// How far away the frames, centres and parameters are.
const FAR: f64 = 1e6;

/// A bound that covers rounding at `FAR` by adding far more than it needs
/// would pass too, so each must also be under this.
const SMALL: f64 = 1e-6;

/// An unevaluated sum of two `f64`s, the second far smaller.
#[derive(Clone, Copy)]
struct Wide(f64, f64);

impl Wide {
    /// `a + b` exactly (Knuth's TwoSum).
    fn sum(a: f64, b: f64) -> Self {
        let s = a + b;
        let shadow = s - a;
        Self(s, (a - (s - shadow)) + (b - shadow))
    }
}

impl From<f64> for Wide {
    fn from(x: f64) -> Self {
        Self(x, 0.0)
    }
}

impl Add for Wide {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let (high, low) = (Self::sum(self.0, other.0), Self::sum(self.1, other.1));
        let middle = Self::sum(high.0, high.1 + low.0);
        Self::sum(middle.0, middle.1 + low.1)
    }
}

impl Mul for Wide {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let p = self.0 * other.0;
        let rest = self.0.mul_add(other.0, -p) + (self.0 * other.1 + self.1 * other.0);
        Self::sum(p, rest)
    }
}

impl Sub for Wide {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + Self(-other.0, -other.1)
    }
}

type Exact = [Wide; 3];

/// `origin + sum of factor * direction`.
fn exact(origin: Point3, terms: &[(Wide, Vector3)]) -> Exact {
    let along = |start: f64, pick: fn(&Vector3) -> f64| {
        terms.iter().fold(Wide::from(start), |sum, (factor, d)| {
            sum + *factor * Wide::from(pick(d))
        })
    };
    [
        along(origin.x, |d| d.x),
        along(origin.y, |d| d.y),
        along(origin.z, |d| d.z),
    ]
}

/// A p-curve of degree 1 or 2 over `[a, b]` in Bezier form, `b - a` a power of
/// two, at `t`.
fn exact_uv(p: &NurbsCurve2, t: f64) -> (Wide, Wide) {
    let domain = p.knots().domain();
    let scale = Wide::from(1.0 / (domain.end() - domain.start()));
    let y = (Wide::from(t) - Wide::from(domain.start())) * scale;
    let x = Wide::from(1.0) - y;
    let along = |pick: fn(&Point2) -> f64| {
        let c: Vec<Wide> = p.control_points().iter().map(|q| pick(q).into()).collect();
        match c[..] {
            [c0, c1] => c0 * x + c1 * y,
            [c0, c1, c2] => c0 * x * x + (c1 + c1) * x * y + c2 * y * y,
            _ => panic!("only degrees 1 and 2"),
        }
    };
    (along(|q| q.u), along(|q| q.v))
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

fn direction(random: &mut Random) -> Vector3 {
    let mut next = || random.between(-1.0, 1.0);
    Vector3::new(next(), next(), next()).normalized().unwrap()
}

/// A frame at `origin` with random axes.
fn turned(random: &mut Random, origin: Point3) -> Frame {
    Frame::new(origin, direction(random), direction(random), tol()).unwrap()
}

fn near(random: &mut Random) -> Point3 {
    let mut next = || random.between(-2.0, 2.0);
    Point3::new(next(), next(), next())
}

fn bezier(a: f64, b: f64, points: Vec<Point2>) -> NurbsCurve2 {
    let count = points.len();
    let knots = [vec![a; count], vec![b; count]].concat();
    let knots = KnotVector::new(count - 1, knots).unwrap();
    NurbsCurve2::new(knots, points, vec![1.0; count]).unwrap()
}

/// `(u, v)` of `point` in `frame`, to rounding.
fn local(frame: &Frame, point: Point3) -> Point2 {
    let d = point - frame.origin();
    Point2::new(d.dot(frame.x_axis()), d.dot(frame.y_axis()))
}

fn plane(frame: Frame) -> Plane {
    let wide = range(-10.0 * FAR, 10.0 * FAR);
    Plane::new(frame, wide, wide, tol()).unwrap()
}

/// `S(p(t))` on a plane, exactly.
fn on_plane(plane: &Plane, p: &NurbsCurve2, t: f64) -> Exact {
    let (u, v) = exact_uv(p, t);
    let f = plane.frame();
    exact(f.origin(), &[(u, f.x_axis()), (v, f.y_axis())])
}

/// Fails unless the bound over few samples covers the error at 200 points,
/// both exactly and as `f64` evaluations find it. `gap(t)` holds the exact
/// `S(p(t))` and `C(t)`.
fn check(
    name: &str,
    curve: &dyn Curve,
    surface: &dyn Surface,
    p: &NurbsCurve2,
    gap: Option<&dyn Fn(f64) -> (Exact, Exact)>,
) {
    let (a, b) = (curve.domain().start(), curve.domain().end());
    let bound = pcurve_error_bound(curve, surface, p, &[a + (b - a) * 0.5]).unwrap();
    assert!(bound < SMALL, "{name}: {bound}");
    for k in 0..=200 {
        let t = (a + (b - a) * (f64::from(k) / 200.0)).min(b);
        let uv = p.point_at(t).unwrap();
        let found = surface.evaluate(uv.u, uv.v).unwrap() - curve.evaluate(t).unwrap();
        assert!(
            found.length() <= bound,
            "{name}: found {} at {t}, over the bound {bound}",
            found.length()
        );
        if let Some(gap) = gap {
            let (s, c) = gap(t);
            let d: [f64; 3] = std::array::from_fn(|k| (s[k] - c[k]).0);
            let length = Vector3::new(d[0], d[1], d[2]).length();
            assert!(
                length <= bound,
                "{name}: the exact error is {length} at {t}, over the bound {bound}"
            );
        }
    }
}

/// `C(t)` on a line, exactly.
fn on_line(line: &Line, t: f64) -> Exact {
    exact(line.origin(), &[(t.into(), line.direction())])
}

#[test]
fn a_plane_whose_frame_is_far_away() {
    let mut random = Random::new(11);
    for case in 0..60 {
        let start = near(&mut random);
        let away = direction(&mut random) * FAR;
        let frame = turned(&mut random, start + away);
        // Through the start of the line, and the line in it, to rounding.
        let frame = Frame::new(
            start + frame.x_axis() * FAR + frame.y_axis() * (0.3 * FAR),
            frame.z_axis(),
            frame.x_axis(),
            tol(),
        )
        .unwrap();
        let along = frame.x_axis() * 0.6 + frame.y_axis() * 0.8;
        let line = Line::new(start, along, range(0.0, 1.0), tol()).unwrap();
        let ends = [0.0, 1.0].map(|t| local(&frame, line.evaluate(t).unwrap()));
        let surface = plane(frame);
        let p = bezier(0.0, 1.0, ends.to_vec());
        check(
            &format!("case {case}"),
            &line,
            &surface,
            &p,
            Some(&|t| (on_plane(&surface, &p, t), on_line(&line, t))),
        );
    }
}

#[test]
fn a_cylinder_whose_frame_is_far_along_its_axis() {
    let mut random = Random::new(12);
    for case in 0..60 {
        let start = near(&mut random);
        let axes = turned(&mut random, start);
        let (axis, r) = (axes.z_axis(), 2.0);
        // At u = 0, the ruling through `start`.
        let origin = start + axis * FAR + axes.x_axis() * -r;
        let frame = Frame::new(origin, axis, axes.x_axis(), tol()).unwrap();
        let heights = range(-2.0 * FAR, 2.0 * FAR);
        let cylinder = Cylinder::new(frame, r, range(0.0, 1.0), heights, tol()).unwrap();
        let line = Line::new(start, axis, range(0.0, 1.0), tol()).unwrap();
        let ends = [0.0, 1.0].map(|t| {
            let d = line.evaluate(t).unwrap() - origin;
            Point2::new(0.0, d.dot(axis))
        });
        let p = bezier(0.0, 1.0, ends.to_vec());
        check(
            &format!("case {case}"),
            &line,
            &cylinder,
            &p,
            Some(&|t| {
                let (_, v) = exact_uv(&p, t);
                let on = exact(origin, &[(r.into(), frame.x_axis()), (v, frame.z_axis())]);
                (on, on_line(&line, t))
            }),
        );
    }
}

#[test]
fn a_line_whose_origin_is_far_away() {
    // Its parameter is then about 1e6 where it is near the plane's origin.
    let mut random = Random::new(13);
    for case in 0..60 {
        let start = near(&mut random);
        let frame = turned(&mut random, start);
        let along = (frame.x_axis() * 0.6 + frame.y_axis() * 0.8)
            .normalized()
            .unwrap();
        let line = Line::new(start + along * -FAR, along, range(FAR, FAR + 1.0), tol()).unwrap();
        let ends = [FAR, FAR + 1.0].map(|t| local(&frame, line.evaluate(t).unwrap()));
        let surface = plane(frame);
        let p = bezier(FAR, FAR + 1.0, ends.to_vec());
        check(
            &format!("case {case}"),
            &line,
            &surface,
            &p,
            Some(&|t| (on_plane(&surface, &p, t), on_line(&line, t))),
        );
    }
}

#[test]
fn a_circle_whose_centre_is_far_away() {
    // About 1 mm of a circle of radius 1e6, on the plane through it. The
    // parabola `(r (1 - t^2 / 2), r t)` is within `r t^3 / 6`, or 1.5e-13, of it.
    let mut random = Random::new(14);
    let end = 2.0_f64.powi(-20);
    for case in 0..60 {
        let start = near(&mut random);
        let frame = turned(&mut random, start);
        let centre = start + frame.x_axis() * -FAR;
        let circle_frame = Frame::new(centre, frame.z_axis(), frame.x_axis(), tol()).unwrap();
        let circle = Circle::new(circle_frame, FAR, range(0.0, end), tol()).unwrap();
        let surface = plane(frame);
        let p = bezier(
            0.0,
            end,
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.0, FAR * end / 2.0),
                Point2::new(-FAR * end * end / 2.0, FAR * end),
            ],
        );
        let on_circle = |t: f64| {
            // The series of cos and sin, whose next terms are below 1e-36.
            let square = Wide::from(t) * Wide::from(t);
            let cos = Wide::from(1.0) - square * Wide::from(0.5) + Wide::from(t.powi(4) / 24.0);
            let sin = Wide::from(t) - Wide::from(t.powi(3) / 6.0);
            let r = Wide::from(FAR);
            let f = circle.frame();
            exact(centre, &[(r * cos, f.x_axis()), (r * sin, f.y_axis())])
        };
        check(
            &format!("case {case}"),
            &circle,
            &surface,
            &p,
            Some(&|t| (on_plane(&surface, &p, t), on_circle(t))),
        );
    }
}

#[test]
fn a_spline_surface_whose_parameters_are_far_from_zero() {
    // A flat patch of side 10 over one unit of each parameter, so that the
    // rounding of (u, v) at 1e6, 1e-10, is 1e-9 on the surface. The points
    // and the curve are exact, so all of the error is found in `f64` only.
    let knots = || KnotVector::new(1, vec![FAR, FAR, FAR + 1.0, FAR + 1.0]).unwrap();
    let corner = |x: f64, y: f64| Point3::new(10.0 * x, 10.0 * y, 0.0);
    let patch = NurbsSurface::new(
        knots(),
        knots(),
        vec![
            corner(0.0, 0.0),
            corner(0.0, 1.0),
            corner(1.0, 0.0),
            corner(1.0, 1.0),
        ],
        vec![1.0; 4],
    )
    .unwrap();
    // Inside the patch: on its edge `p` can round to just outside the domain.
    for (name, from, to) in [
        ("along u", (0.25, 0.5), (0.75, 0.5)),
        ("along v", (0.5, 0.25), (0.5, 0.75)),
    ] {
        let unit = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = [from, to].map(|(x, y)| corner(x, y)).to_vec();
        let curve = NurbsCurve::new(unit, ends, vec![1.0; 2]).unwrap();
        let path = [from, to].map(|(x, y)| Point2::new(FAR + x, FAR + y));
        check(name, &curve, &patch, &bezier(0.0, 1.0, path.to_vec()), None);
    }
}

/// A bound of the exact p-curve through `path`, over the ends of `curve` alone,
/// in units of `32 * f64::EPSILON`.
fn allowance(curve: &dyn Curve, surface: &dyn Surface, path: &[(f64, f64)]) -> f64 {
    let domain = curve.domain();
    let points = path.iter().map(|&(u, v)| Point2::new(u, v)).collect();
    let p = bezier(domain.start(), domain.end(), points);
    pcurve_error_bound(curve, surface, &p, &[]).unwrap() / (32.0 * f64::EPSILON)
}

/// What a spline of at most 16 steps counts as: how far its farthest control point
/// is, and 1/16 for each step of the diagonal of the box of its control points,
/// times the ratio of its largest weight to its smallest.
fn spline(farthest: f64, steps: i32, ratio: f64, diagonal: f64) -> f64 {
    farthest + f64::from(steps) / 16.0 * ratio * diagonal
}

#[test]
fn an_exact_p_curve_is_left_with_the_allowance_of_each_term_that_is_added_up() {
    // Every number is exact in binary, so the sampled errors are 0, and no
    // fourth derivative is left. The rest is the allowance, worked by hand.
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let unturned = |origin| Frame::new(origin, z, x, tol()).unwrap();
    let close = |found: f64, terms: f64| {
        assert!(
            (found - terms).abs() < 1e-9 * terms,
            "{found} against {terms}"
        );
    };

    // A plane at (3, 4, 0), 5 away: u goes from 1 to 7 and v is 2. A line from
    // (8, 6, 0), 10 away, with a parameter of up to 4.
    let line = Line::new(at(8.0, 6.0, 0.0), x, range(-4.0, 2.0), tol()).unwrap();
    let found = allowance(
        &line,
        &plane(unturned(at(3.0, 4.0, 0.0))),
        &[(1.0, 2.0), (7.0, 2.0)],
    );
    close(found, 5.0 + spline(7.0, 1, 1.0, 6.0) + 2.0 + 10.0 + 4.0);

    // A cylinder of radius 4 with its centre 12 below the origin: v goes from
    // 12 to 14, and u is multiplied by the radius. Its ruling at u, from a point 4
    // away from the origin, with a parameter of up to 2.
    let cylinder = Cylinder::new(
        unturned(at(0.0, 0.0, -12.0)),
        4.0,
        range(0.0, 4.0),
        range(0.0, 20.0),
        tol(),
    )
    .unwrap();
    for u in [0.0, 3.0] {
        let foot = cylinder.evaluate(u, 12.0).unwrap();
        let line = Line::new(foot, z, range(0.0, 2.0), tol()).unwrap();
        let found = allowance(&line, &cylinder, &[(u, 12.0), (u, 14.0)]);
        close(
            found,
            12.0 + 4.0 + 4.0 * u + spline(14.0, 1, 1.0, 2.0) + 4.0 + 2.0,
        );
    }

    // The patch (2u, 3v, 0) over [4, 8] in both: its control points go from
    // (8, 12, 0) to (16, 24, 0), u from 4 to 8 at speed 2, and v is 4 at speed 3.
    // The curve goes from (8, 12, 0) to (16, 12, 0), 20 away.
    let knots = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let corners = [(4.0, 4.0), (4.0, 8.0), (8.0, 4.0), (8.0, 8.0)];
    let net = corners.map(|(u, v)| at(2.0 * u, 3.0 * v, 0.0)).to_vec();
    let patch = NurbsSurface::new(knots(4.0, 8.0), knots(4.0, 8.0), net, vec![1.0; 4]).unwrap();
    let ends = vec![at(8.0, 12.0, 0.0), at(16.0, 12.0, 0.0)];
    let curve = NurbsCurve::new(knots(0.0, 1.0), ends, vec![1.0; 2]).unwrap();
    let found = allowance(&curve, &patch, &[(4.0, 4.0), (8.0, 4.0)]);
    let surface = spline(16.0_f64.hypot(24.0), 2, 1.0, 8.0_f64.hypot(12.0));
    close(
        found,
        surface + 2.0 * spline(8.0, 1, 1.0, 4.0) + 12.0 + spline(20.0, 1, 1.0, 8.0),
    );

    // The parabola (t, t^2) on a plane at the origin, h = 1. S_v v'' and C''
    // are 2 each and cancel, and h^2/8 of their sizes is allowed as well.
    let bent = [(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)];
    let curve = NurbsCurve::new(
        KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap(),
        bent.map(|(x, y)| at(x, y, 0.0)).to_vec(),
        vec![1.0; 3],
    )
    .unwrap();
    let found = allowance(&curve, &plane(unturned(at(0.0, 0.0, 0.0))), &bent);
    let side = spline(1.0, 2, 1.0, 1.0);
    let diagonal = 2.0_f64.sqrt();
    close(
        found,
        side + side + spline(diagonal, 2, 1.0, diagonal) + (2.0 + 2.0) / 8.0,
    );
}

/// Bezier knots of degree `p` on `[0, 1]`.
fn whole(p: usize) -> KnotVector {
    KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap()
}

/// The spline of degree `p` that stands still at `point`.
fn still_curve(p: usize, point: Point3) -> NurbsCurve {
    NurbsCurve::new(whole(p), vec![point; p + 1], vec![1.0; p + 1]).unwrap()
}

/// The patch of degrees `p` and `q` that is only `point`.
fn still_patch(p: usize, q: usize, point: Point3) -> NurbsSurface {
    let count = (p + 1) * (q + 1);
    NurbsSurface::new(whole(p), whole(q), vec![point; count], vec![1.0; count]).unwrap()
}

/// A spline is evaluated in as many steps as its degree, a surface in as many as
/// both of its degrees, and each step rounds. 16 steps are allowed for by the
/// same `32 * f64::EPSILON` as any other shape (`<=`), and more of them by `2 *
/// f64::EPSILON` each. Nothing moves here, so the bound is the allowance alone,
/// and none of it is for the shares of points that are apart.
#[test]
fn a_spline_of_more_than_16_steps_is_allowed_more() {
    let close = |found: f64, terms: f64, steps: usize| {
        assert!(
            (found - terms).abs() < 1e-9 * terms,
            "{steps} steps: {found} against {terms}"
        );
    };
    let away = Point3::new(6.0, 8.0, 0.0);
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let at_origin = |point| plane(Frame::new(point, z, x, tol()).unwrap());
    for (steps, share) in [
        (1, 1.0),
        (15, 1.0),
        (16, 1.0),
        (17, 17.0 / 16.0),
        (25, 25.0 / 16.0),
    ] {
        let curve = still_curve(steps, away);
        let found = allowance(&curve, &at_origin(away), &[(0.0, 0.0), (0.0, 0.0)]);
        close(found, 10.0 + 10.0 * share, steps);

        // The p-curve stands still at (6, 8) on a plane at the origin.
        let still = NurbsCurve2::new(
            whole(steps),
            vec![Point2::new(6.0, 8.0); steps + 1],
            vec![1.0; steps + 1],
        )
        .unwrap();
        let flat = at_origin(Point3::new(0.0, 0.0, 0.0));
        let bound = pcurve_error_bound(&still_curve(1, away), &flat, &still, &[]).unwrap();
        let found = bound / (32.0 * f64::EPSILON);
        close(found, (6.0 + 8.0) * share + 10.0, steps);
    }
    for (p, q, share) in [
        (8, 7, 1.0),
        (8, 8, 1.0),
        (15, 1, 1.0),
        (1, 16, 17.0 / 16.0),
        (9, 8, 17.0 / 16.0),
        (25, 25, 50.0 / 16.0),
    ] {
        let patch = still_patch(p, q, away);
        let found = allowance(&still_curve(1, away), &patch, &[(0.0, 0.0), (1.0, 1.0)]);
        close(found, 10.0 * share + 10.0, p + q);
    }
}

/// The highest degrees that there are, 75 steps in all. Both shapes stand still
/// at one point, so the true error is 0. The point and the parameter were
/// searched for: there nearly every step rounds away from the point, on the
/// curve to one side of it and on the patch to the other. An allowance that did
/// not grow with the degrees would be 1.17 times too small.
#[test]
fn the_bound_covers_the_rounding_of_splines_of_the_highest_degree() {
    let (m, t) = (1.0001199324317673, 7.066196763089633e-8);
    let point = Point3::new(m, m, m);
    let (curve, patch) = (still_curve(25, point), still_patch(25, 25, point));
    let end = Point2::new(0.25, 2.0_f64.powi(-13));
    let path = bezier(0.0, 1.0, vec![Point2::new(0.0, 0.0), end]);
    let bound = pcurve_error_bound(&curve, &patch, &path, &[]).unwrap();
    let uv = path.point_at(t).unwrap();
    let found = patch.evaluate(uv.u, uv.v).unwrap() - curve.evaluate(t).unwrap();
    let found = found.length();
    assert!(found > 1e-14, "the point is still a hard one: {found}");
    assert!(found <= bound, "{found} over the bound {bound}");
}

/// Uneven weights in `u`, and an isoline just before the end of the span. There
/// `1 - alpha` has lost digits, and the point moves by that times the ratio of
/// the weights. Only the allowance covers it, however many samples there are,
/// since an isoline of a bilinear patch has no fourth derivative. Each `u` was
/// searched for.
#[test]
fn the_bound_covers_the_rounding_of_a_surface_with_uneven_weights() {
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    for (ratio, u, least) in [
        (1e2, -4.1219074773623875e-4, 3e-14),
        (1e3, -4.518873255288228e-5, 3e-13),
        (1e4, -5.180028480269139e-6, 3e-12),
    ] {
        let patch = NurbsSurface::new(
            KnotVector::new(1, vec![-1.1, -1.1, 0.0, 0.0]).unwrap(),
            whole(1),
            vec![at(-1.0, 0.0), at(-1.0, 0.0), at(1.0, 0.0), at(1.0, 1.0)],
            vec![ratio, ratio, 1.0, 1.0],
        )
        .unwrap();
        let ends = [0.0, 1.0].map(|v| patch.evaluate(u, v).unwrap());
        let curve = NurbsCurve::new(whole(1), ends.to_vec(), vec![1.0; 2]).unwrap();
        let path = bezier(0.0, 1.0, vec![Point2::new(u, 0.0), Point2::new(u, 1.0)]);

        // The share of the row at -1.1, from no difference that cancels, so to
        // about 1e-16. Both sides are straight, so the error is largest at an end.
        let first = u / -1.1;
        let share = first * ratio / (first * ratio + (1.0 - first));
        let exact = [0.0, 1.0].map(|v| at(1.0 - 2.0 * share, (1.0 - share) * v));
        let [a, b] = [0, 1].map(|k| (exact[k] - ends[k]).length());
        let error = a.max(b);
        assert!(error > least, "{ratio}: still a hard parameter: {error}");

        for samples in [vec![], (0..=64).map(|k| f64::from(k) / 64.0).collect()] {
            let bound = pcurve_error_bound(&curve, &patch, &path, &samples).unwrap();
            assert!(error <= bound, "{ratio}: {error} over the bound {bound}");
        }
    }
}

/// The ratio of the weights multiplies what each step is allowed for the shares of
/// the points it blends, on the surface, the p-curve and the curve. By hand.
#[test]
fn uneven_weights_are_allowed_for_by_their_ratio_and_the_size_of_the_spline() {
    let at = |(x, y): (f64, f64)| Point3::new(x, y, 0.0);
    let close = |found: f64, terms: f64, within: f64| {
        assert!(
            (found - terms).abs() < within * terms,
            "{found} against {terms}"
        );
    };

    // A patch of 3 by 4 with a ratio of 3. S_v is at most 3 times 4, and the
    // isoline u = 0, on which v goes from 0 to 1, is exact.
    let net = [(0.0, 0.0), (0.0, 4.0), (3.0, 0.0), (3.0, 4.0)].map(at);
    let weights = vec![3.0, 3.0, 1.0, 1.0];
    let patch = NurbsSurface::new(whole(1), whole(1), net.to_vec(), weights).unwrap();
    let curve = NurbsCurve::new(whole(1), net[..2].to_vec(), vec![1.0; 2]).unwrap();
    let found = allowance(&curve, &patch, &[(0.0, 0.0), (0.0, 1.0)]);
    let terms =
        spline(5.0, 2, 3.0, 5.0) + 3.0 * 4.0 * spline(1.0, 1, 1.0, 1.0) + spline(4.0, 1, 1.0, 4.0);
    close(found, terms, 1e-9);

    // One path as the curve and as the p-curve on a plane at the origin, which
    // round alike. This many samples leave next to nothing else.
    let path = [(0.0, 0.0), (3.0, 0.0), (3.0, 4.0)];
    let weights = vec![1.0, 3.0, 2.0];
    let curve = NurbsCurve::new(whole(2), path.map(at).to_vec(), weights.clone()).unwrap();
    let points = path.map(|(u, v)| Point2::new(u, v)).to_vec();
    let p = NurbsCurve2::new(whole(2), points, weights).unwrap();
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let flat = plane(Frame::new(at((0.0, 0.0)), z, x, tol()).unwrap());
    let samples: Vec<f64> = (0..=65_536).map(|k| f64::from(k) / 65_536.0).collect();
    let bound = pcurve_error_bound(&curve, &flat, &p, &samples).unwrap();
    let terms = [3.0, 4.0, 5.0].map(|size| spline(size, 2, 3.0, size));
    close(
        bound / (32.0 * f64::EPSILON),
        terms.iter().sum::<f64>(),
        0.01,
    );
}

/// The ratio of these weights is infinite as an `f64`, and still adds nothing: a
/// step between equal points gives that point whatever its shares are.
#[test]
fn weights_do_not_count_where_a_spline_stands_still() {
    let away = Point3::new(6.0, 8.0, 0.0);
    let weights = |count: usize| (0..count).map(|i| [1e-300, 1e300][i % 2]).collect();
    let curve = NurbsCurve::new(whole(3), vec![away; 4], weights(4)).unwrap();
    let patch = NurbsSurface::new(whole(1), whole(2), vec![away; 6], weights(6)).unwrap();
    let still = NurbsCurve2::new(whole(3), vec![Point2::new(0.5, 0.25); 4], weights(4)).unwrap();
    let bound = pcurve_error_bound(&curve, &patch, &still, &[]).unwrap();
    let found = bound / (32.0 * f64::EPSILON);
    assert!((20.0..20.5).contains(&found), "{found}");
}

#[test]
fn a_circle_and_an_ellipse_are_allowed_for_the_centre_and_the_larger_radius() {
    // At most 1 mm of a curve through the origin, along y, whose radii are `a`
    // and `b` times 2^20 and whose centre is `a` times that away. The error that
    // is sampled is below 1e-9, a hundredth of the allowance.
    let size = 2.0_f64.powi(20);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let from = |a: f64| Frame::new(origin + x * (-a * size), z, x, tol()).unwrap();
    let on = range(0.0, 1.0 / size);
    let circle = Circle::new(from(1.0), size, on, tol()).unwrap();
    let ellipse = |a, b| Ellipse::new(from(a), a * size, b * size, on, tol()).unwrap();
    let shapes: [(&dyn Curve, f64, f64); 3] = [
        (&circle, 1.0, 1.0),
        (&ellipse(1.0, 0.5), 1.0, 0.5),
        (&ellipse(0.5, 1.0), 0.5, 1.0),
    ];
    let flat = plane(from(0.0));
    for (curve, a, b) in shapes {
        let path = [(0.0, 0.0), (0.0, 0.5 * b), (-0.5 * a / size, b)];
        let over = allowance(curve, &flat, &path) / size - (a + a.max(b));
        assert!((0.0..0.1).contains(&over), "radii {a} and {b}: {over}");
    }
}
