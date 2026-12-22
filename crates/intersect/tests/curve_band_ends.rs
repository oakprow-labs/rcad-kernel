//! Curves that start or end within the tolerance of a surface's carrier but
//! off its patch. Such an end is not a point of the result, so it must not
//! stand for a crossing that is on the patch.
//!
//! Each `Pair` crosses its carrier so flatly that the curve stays within the
//! tolerance for a long way on both sides of the crossing, and the patch can
//! be cut anywhere along it.

use crate::curve_conic_cylinder::Stream;
use crate::curve_roots::{domain, point, solve, vector};
use crate::fixtures::{cylinder, frame, plane, range};
use geometry::{Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Point3, Surface};
use intersect::Contact::{self, Tangent, Transversal};
use intersect::CurveSurfaceIntersection;
use numeric::Tolerance;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

const LINEAR: f64 = 1e-6;

fn tol() -> Tolerance {
    Tolerance::new(LINEAR, 1e-11).unwrap()
}

/// The points of `result` against parameters to within `slack`, and contacts.
fn expect(what: &str, result: &CurveSurfaceIntersection, slack: f64, expected: &[(f64, Contact)]) {
    let found: Vec<_> = result
        .points()
        .iter()
        .map(|p| (p.parameter, p.contact))
        .collect();
    let same = found.len() == expected.len()
        && found
            .iter()
            .zip(expected)
            .all(|(f, e)| (f.0 - e.0).abs() <= slack && f.1 == e.1);
    assert!(same, "{what}: {found:?} for {expected:?}");
}

/// A curve that crosses a carrier at `root` and is within the tolerance of it
/// for more than `band` on both sides.
struct Pair {
    name: &'static str,
    root: f64,
    band: f64,
    /// How well the parameter of the crossing is determined.
    slack: f64,
    curve: fn(f64, f64) -> Box<dyn Curve>,
    /// The part of the carrier beside the curve between two parameters.
    patch: fn(f64, f64) -> Box<dyn Surface>,
}

const TILT: f64 = FRAC_PI_4;

/// The ellipse `(a cos t, b sin t, b sin t)`: seen along the z axis its
/// semi-axes are `a` and `b`, and its height is `b sin t`.
fn tilted_ellipse(a: f64, b: f64, d: ParameterRange) -> Ellipse {
    let f = frame([0.0; 3], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]);
    Ellipse::new(f, a, b / TILT.cos(), d, tol()).unwrap()
}

/// The parameter where `osculating` has the curvature of the ellipse
/// `(3 cos t, sin t)`.
const OSCULATION: f64 = 0.5;

/// The axis of the cylinder that osculates `tilted_ellipse(3, 1)` at
/// `OSCULATION`, moved towards the origin by `shrink` of its distance, and the
/// radius that puts that point on it.
fn osculating(shrink: f64) -> ([f64; 2], f64) {
    let (s, c) = OSCULATION.sin_cos();
    let at = [8.0 / 3.0 * c.powi(3), -8.0 * s.powi(3)].map(|x| x * (1.0 - shrink));
    (at, (3.0 * c - at[0]).hypot(s - at[1]))
}

fn osculating_patch(shrink: f64, wider: f64, v: (f64, f64)) -> Cylinder {
    let (at, radius) = osculating(shrink);
    let f = frame([at[0], at[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, radius + wider, ParameterRange::FULL_TURN, v)
}

/// The semi-axes of an ellipse that hugs the cylinder of radius 3: the
/// distance from the wall is about `4e-6 cos 2t`.
const HUGGING: (f64, f64) = (3.0 + 4.0 * LINEAR, 3.0 - 4.0 * LINEAR);

fn hugging_root() -> f64 {
    let (a, b) = HUGGING;
    ((3.0 - b) * (3.0 + b) / ((a - b) * (a + b))).sqrt().acos()
}

fn pairs() -> [Pair; 5] {
    [
        Pair {
            name: "line, plane",
            root: 0.0,
            band: 0.9,
            slack: 1e-9,
            curve: |from, to| {
                let d = vector([1.0, 0.0, -LINEAR]);
                Box::new(Line::new(point([0.0; 3]), d, range(from, to), tol()).unwrap())
            },
            patch: |from, to| {
                let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                Box::new(plane(f, (from, to), (-1.0, 1.0)))
            },
        },
        Pair {
            name: "line, cylinder",
            root: 0.0,
            band: 0.9,
            slack: 1e-9,
            curve: |from, to| {
                let d = vector([LINEAR, 0.0, 1.0]);
                let on = point([1.0, 0.0, 0.0]);
                Box::new(Line::new(on, d, range(from, to), tol()).unwrap())
            },
            patch: |from, to| {
                let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                Box::new(cylinder(f, 1.0, ParameterRange::FULL_TURN, (from, to)))
            },
        },
        Pair {
            name: "circle, plane",
            root: 0.0,
            band: 0.09,
            slack: 1e-9,
            curve: |from, to| {
                let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                Box::new(Circle::new(f, 1.0, range(from, to), tol()).unwrap())
            },
            patch: |from, to| {
                let f = frame([0.0; 3], [0.0, -1e-5, 1.0], [1.0, 0.0, 0.0]);
                Box::new(plane(f, (0.0, 2.0), (from.sin(), to.sin())))
            },
        },
        Pair {
            name: "hugging ellipse, cylinder",
            root: hugging_root(),
            band: 0.12,
            slack: 1e-9,
            curve: |from, to| {
                let (a, b) = HUGGING;
                Box::new(tilted_ellipse(a, b, range(from, to)))
            },
            patch: |from, to| {
                let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let v = (3.0 * from.sin(), 3.0 * to.sin());
                Box::new(cylinder(f, 3.0, range(0.0, FRAC_PI_2), v))
            },
        },
        Pair {
            name: "osculating ellipse, cylinder",
            root: OSCULATION,
            band: 8e-3,
            slack: 1e-4,
            curve: |from, to| Box::new(tilted_ellipse(3.0, 1.0, range(from, to))),
            patch: |from, to| Box::new(osculating_patch(0.0, 0.0, (from.sin(), to.sin()))),
        },
    ]
}

#[test]
fn an_end_in_the_band_but_off_the_patch_leaves_the_crossing_on_it() {
    for p in pairs() {
        let at = |share: f64| p.root + share * p.band;
        for share in [0.95, 0.5, 0.25] {
            let curve = (p.curve)(at(-share), at(3.0));
            let what = format!("{}, starts at -{share}", p.name);
            let wide = solve(&*curve, &*(p.patch)(at(-2.0), at(2.0)), tol());
            expect(&what, &wide, 0.0, &[(at(-share), Transversal)]);
            let cut = solve(&*curve, &*(p.patch)(at(-0.2), at(2.0)), tol());
            expect(&what, &cut, p.slack, &[(p.root, Transversal)]);

            let curve = (p.curve)(at(-3.0), at(share));
            let what = format!("{}, ends at {share}", p.name);
            let wide = solve(&*curve, &*(p.patch)(at(-2.0), at(2.0)), tol());
            expect(&what, &wide, 0.0, &[(at(share), Transversal)]);
            let cut = solve(&*curve, &*(p.patch)(at(-2.0), at(0.2)), tol());
            expect(&what, &cut, p.slack, &[(p.root, Transversal)]);
        }
    }
}

#[test]
fn a_crossing_is_not_lost_to_a_start_below_the_edge_of_the_patch() {
    let line = Line::new(
        point([0.0, 0.0, 5e-7]),
        vector([1.0, 0.0, -1e-6]),
        range(0.0, 2.0),
        tol(),
    );
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let floor = plane(f, (0.3, 3.0), (-1.0, 1.0));
    let result = solve(&line.unwrap(), &floor, tol());
    expect("line", &result, 1e-9, &[(0.5, Transversal)]);

    let ellipse = tilted_ellipse(3.0, 1.0, domain(0.496, 2.496));
    let cut = osculating_patch(0.0, 0.0, (0.498_f64.sin(), 10.0));
    let result = solve(&ellipse, &cut, tol());
    expect("ellipse", &result, 1e-4, &[(0.5, Transversal)]);
    assert!((result.points()[0].uv.v - 0.5_f64.sin()).abs() < 1e-4);
    let whole = osculating_patch(0.0, 0.0, (-10.0, 10.0));
    let result = solve(&ellipse, &whole, tol());
    expect("ellipse", &result, 0.0, &[(0.496, Transversal)]);
}

#[test]
fn an_end_on_the_patch_stands_for_a_crossing_off_it() {
    for p in pairs() {
        let at = |share: f64| p.root + share * p.band;
        let curve = (p.curve)(at(-0.5), at(3.0));
        let result = solve(&*curve, &*(p.patch)(at(-2.0), at(-0.2)), tol());
        expect(p.name, &result, 0.0, &[(at(-0.5), Transversal)]);
        let curve = (p.curve)(at(-3.0), at(0.5));
        let result = solve(&*curve, &*(p.patch)(at(0.2), at(2.0)), tol());
        expect(p.name, &result, 0.0, &[(at(0.5), Transversal)]);
    }
}

#[test]
fn an_end_and_a_crossing_that_are_both_off_the_patch_are_no_points() {
    for p in pairs() {
        let at = |share: f64| p.root + share * p.band;
        let curve = (p.curve)(at(-0.5), at(3.0));
        let result = solve(&*curve, &*(p.patch)(at(0.2), at(2.0)), tol());
        assert!(result.is_empty(), "{}: {result:?}", p.name);
        let curve = (p.curve)(at(-3.0), at(0.5));
        let result = solve(&*curve, &*(p.patch)(at(-2.0), at(-0.2)), tol());
        assert!(result.is_empty(), "{}: {result:?}", p.name);
    }
}

#[test]
fn an_end_past_the_crossing_and_off_the_patch_is_no_point() {
    for p in pairs() {
        let at = |share: f64| p.root + share * p.band;
        let curve = (p.curve)(at(0.5), at(3.0));
        let result = solve(&*curve, &*(p.patch)(at(-2.0), at(2.0)), tol());
        expect(p.name, &result, 0.0, &[(at(0.5), Tangent)]);
        let result = solve(&*curve, &*(p.patch)(at(-2.0), at(0.2)), tol());
        assert!(result.is_empty(), "{}: {result:?}", p.name);
    }
}

#[test]
fn an_end_stands_for_a_crossing_only_if_it_is_less_than_the_tolerance_from_the_patch() {
    // The start is 3 units over the plane and 4 past the edge of the patch,
    // so 5 from the patch, and the tolerance is about 5: the end is within
    // the tolerance of the carrier in all three cases.
    const UNIT: f64 = 1.0 / 4096.0;
    let line = Line::new(
        point([-4.0 * UNIT, 0.0, 3.0 * UNIT]),
        vector([64.0, 0.0, -3.0]),
        range(0.0, 1.0),
        tol(),
    )
    .unwrap();
    let edge = plane(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (0.0, 2.0),
        (-1.0, 1.0),
    );
    let root = UNIT * 64.0_f64.hypot(3.0);
    let just = UNIT / 1048576.0;
    for (linear, expected) in [
        (5.0 * UNIT + just, 0.0),
        (5.0 * UNIT, root),
        (5.0 * UNIT - just, root),
    ] {
        let t = Tolerance::new(linear, 1e-11).unwrap();
        let result = solve(&line, &edge, t);
        expect("3-4-5", &result, 1e-12, &[(expected, Transversal)]);
    }
}

#[test]
fn a_touch_is_kept_when_the_end_beside_it_is_off_the_patch() {
    let dip = 0.5 * LINEAR;
    let half = dip.sqrt();
    let line = |from: f64, to: f64| {
        let (o, d) = (point([1.0 - dip, 0.0, 0.0]), vector([0.0, 1.0, 1.0]));
        Line::new(o, d, range(from, to), tol()).unwrap()
    };
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let above = cylinder(f, 1.0, ParameterRange::FULL_TURN, (-0.1 * half, 1.0));
    let below = cylinder(f, 1.0, ParameterRange::FULL_TURN, (-1.0, 0.1 * half));
    for near in [0.5, 1.2, 1.6] {
        let start = solve(&line(-near * half, 1.0), &above, tol());
        expect("line, start", &start, 1e-9, &[(0.0, Tangent)]);
        let end = solve(&line(-1.0, near * half), &below, tol());
        expect("line, end", &end, 1e-9, &[(0.0, Tangent)]);
    }

    // `(cos t, 0, -sin t)`, lowest at a quarter turn.
    let circle = |from: f64, to: f64| {
        let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        Circle::new(f, 1.0, range(from, to), tol()).unwrap()
    };
    let f = frame([0.0, 0.0, dip - 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let after = plane(f, (-2.0, 0.1 * half), (-1.0, 1.0));
    for near in [0.5, 1.2, 1.6] {
        let start = FRAC_PI_2 - near * half;
        for end in [3.0, start + TAU] {
            let result = solve(&circle(start, end), &after, tol());
            expect("circle", &result, 1e-9, &[(FRAC_PI_2, Tangent)]);
        }
    }
}

#[test]
fn a_seam_in_the_band_but_off_the_patch_leaves_the_crossing_on_it() {
    for p in pairs().into_iter().skip(2) {
        let at = |share: f64| p.root + share * p.band;
        for share in [0.9, 0.5, 0.25] {
            let curve = (p.curve)(at(-share), at(-share) + TAU);
            let what = format!("{}, seam at -{share}", p.name);
            let result = solve(&*curve, &*(p.patch)(at(-0.2), at(2.0)), tol());
            expect(&what, &result, p.slack, &[(p.root, Transversal)]);
            let curve = (p.curve)(at(share), at(share) + TAU);
            let what = format!("{}, seam at {share}", p.name);
            let result = solve(&*curve, &*(p.patch)(at(-2.0), at(0.2)), tol());
            expect(&what, &result, p.slack, &[(p.root + TAU, Transversal)]);
        }
    }
}

#[test]
fn an_end_a_rounding_error_from_the_tolerance_does_not_lose_its_crossing() {
    let mut random = Stream(0x9E37_79B9_7F4A_7C15);
    let (a, b) = HUGGING;
    let root = hugging_root();
    // Where the distance from the wall is one tolerance, before the root.
    let reach = |r: f64| ((r - b) * (r + b) / ((a - b) * (a + b))).sqrt().acos();
    let edge = reach(3.0 + LINEAR);
    for case in 0..2000 {
        let origin = Point3::new(0.0, 0.0, 0.0) + random.vector() * 20.0;
        let Ok(f) = Frame::new(origin, random.vector(), random.vector(), tol()) else {
            continue;
        };
        let wall = cylinder(f, 3.0, ParameterRange::FULL_TURN, (-10.0, 10.0));
        let normal = f.z_axis() * TILT.cos() - f.y_axis() * TILT.sin();
        let level = Frame::new(origin, normal, f.x_axis(), tol()).unwrap();
        let start = edge + 1e-9 * random.next();
        let ellipse = Ellipse::new(level, a, b / TILT.cos(), domain(start, 1.5), tol()).unwrap();
        let result = solve(&ellipse, &wall, tol());
        let [only] = result.points() else {
            panic!("case {case}: {result:?}");
        };
        assert_eq!(only.contact, Transversal, "case {case}");
        let near = |t: f64| (only.parameter - t).abs() < 1e-8;
        assert!(near(start) || near(root), "case {case}: {only:?}");
    }
}

#[test]
fn a_seam_a_rounding_error_from_the_tolerance_is_not_two_points() {
    // The circle is farthest from the axis at its seam, one tolerance past
    // the wall.
    let mut random = Stream(0x2545_F491_4F6C_DD1D);
    let mut touches = 0;
    for case in 0..4000 {
        let origin = Point3::new(0.0, 0.0, 0.0) + random.vector() * 20.0;
        let Ok(f) = Frame::new(origin, random.vector(), random.vector(), tol()) else {
            continue;
        };
        let wall = 5.0 - LINEAR * (1.0 + 1e-9 * random.next());
        let wall = cylinder(f, wall, ParameterRange::FULL_TURN, (-10.0, 10.0));
        let centre = origin + f.x_axis() * 2.0;
        let about = Frame::new(centre, f.z_axis(), f.x_axis(), tol()).unwrap();
        let circle = Circle::new(about, 3.0, ParameterRange::FULL_TURN, tol()).unwrap();
        let result = solve(&circle, &wall, tol());
        let at_seam = |t: f64| t == 0.0 || t == TAU;
        let seams = result.points().iter().filter(|p| at_seam(p.parameter));
        let seams = seams.count();
        assert!(seams <= 1, "case {case}: {result:?}");
        touches += seams;
    }
    assert!(touches > 1000, "{touches}");
}
