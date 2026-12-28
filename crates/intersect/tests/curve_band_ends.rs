//! Curves that start or end within the tolerance of a surface's carrier but
//! off its patch. Such an end is not a point of the result, so it must not
//! stand for a crossing that is on the patch.
//!
//! Each `Pair` crosses its carrier so flatly that the curve stays within the
//! tolerance for a long way on both sides of the crossing, and the patch can
//! be cut anywhere along it.

use crate::curve_conic_cylinder::{Stream, cylinder_of};
use crate::curve_roots::{domain, point, solve, vector};
use crate::fixtures::{cylinder, frame, plane, range};
use geometry::{Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Point3, Surface};
use numeric::Tolerance;
use rcad_intersect::Contact::{self, Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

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

/// `osculating(shrink)`'s cylinder, open by `gap` either way of the point of
/// the ellipse at `seam`.
fn open_at(shrink: f64, seam: f64, gap: f64) -> Cylinder {
    let (at, radius) = osculating(shrink);
    let (s, c) = seam.sin_cos();
    let towards = [3.0 * c - at[0], s - at[1], 0.0];
    let f = frame([at[0], at[1], 0.0], [0.0, 0.0, 1.0], towards);
    cylinder(f, radius, range(gap, TAU - gap), (0.0, 0.8))
}

/// With `osculating(SPLIT)` the ellipse crosses the wall three times within
/// the tolerance: at `OSCULATION` and `SIDE` either way of it, to 1e-5.
const SPLIT: f64 = 1e-6;
const SIDE: f64 = 1.412e-3;

#[test]
fn a_seam_off_the_patch_does_not_split_a_crossing_into_several_points() {
    for off in [-1.5 * SIDE, -0.5 * SIDE, 0.5 * SIDE, 1.5 * SIDE] {
        let seam = OSCULATION + off;
        let ellipse = tilted_ellipse(3.0, 1.0, domain(seam, seam + TAU));
        let result = solve(&ellipse, &open_at(SPLIT, seam, 1e-5), tol());
        let root = OSCULATION + if off > 0.0 { TAU } else { 0.0 };
        expect(
            &format!("seam at {off}"),
            &result,
            1e-5,
            &[(root, Transversal)],
        );
    }
}

#[test]
fn a_seam_off_the_patch_does_not_split_a_touch_into_several_points() {
    // Seen along the axis the circle is `(2 + 3 cos t, 3 sin t)`: farthest from
    // the axis at 0, half a tolerance past the wall, which it crosses about
    // 9e-4 either way.
    let radius = 5.0 - 0.5 * LINEAR;
    for seam in [-1e-3, -4e-4, 4e-4, 1e-3] {
        let f = frame([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let circle = Circle::new(f, 3.0, domain(seam, seam + TAU), tol()).unwrap();
        let towards = [2.0 + 3.0 * f64::cos(seam), 3.0 * f64::sin(seam), 0.0];
        let about = frame([0.0; 3], [0.0, 0.0, 1.0], towards);
        let open = cylinder(about, radius, range(1e-5, TAU - 1e-5), (-1.0, 1.0));
        let touch = if seam > 0.0 { TAU } else { 0.0 };
        let result = solve(&circle, &open, tol());
        expect(
            &format!("seam at {seam}"),
            &result,
            1e-9,
            &[(touch, Tangent)],
        );
        let whole = solve(&circle, &cylinder_of(radius), tol());
        expect(&format!("seam at {seam}"), &whole, 0.0, &[(seam, Tangent)]);
    }
}

#[test]
fn a_seam_off_the_patch_does_not_change_the_answer() {
    // `(cos t, 0, -sin t)` dips half a tolerance through the plane at a quarter
    // turn, and the patch is cut at five places across the dip.
    let dip = 0.5 * LINEAR;
    let half = (1.0 - dip).acos();
    let at = |share: f64| FRAC_PI_2 - share * half;
    let points = |seam: f64, edge: f64| {
        let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let circle = Circle::new(f, 1.0, domain(seam, seam + TAU), tol()).unwrap();
        let f = frame([0.0, 0.0, dip - 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let cut = plane(f, (at(edge).cos(), 2.0), (-1.0, 1.0));
        let result = solve(&circle, &cut, tol());
        let points = result.points().iter().map(|p| p.contact);
        points.collect::<Vec<_>>()
    };
    for (seam, edge) in [
        (0.5, 0.8),
        (-0.5, 0.2),
        (-0.5, -0.2),
        (-1.2, -0.8),
        (-1.2, -1.1),
    ] {
        let away = points(4.0, edge);
        assert_eq!(
            points(at(seam), edge),
            away,
            "seam at {seam}, cut at {edge}"
        );
    }
}

#[test]
fn two_crossings_beside_an_end_off_the_patch_are_one_touch_between_them() {
    // Between two of the crossings the ellipse is furthest past the wall at
    // `1 / sqrt(3)` of the way to the outer one. An end 0.8 of the way to the
    // other outer one has the peak on its own side on the stretch as well.
    // The far end of the arc is before or after the next stationary point.
    let peak = SIDE / 3.0_f64.sqrt();
    let between = |from: f64, to: f64| osculating_patch(SPLIT, 0.0, (from.sin(), to.sin()));
    let whole = between(0.45, 0.55);
    for near in [0.5 * SIDE, 0.8 * SIDE] {
        for far in [0.5, 4.0] {
            let what = format!("end {near} away, far end {far}");
            let start = OSCULATION - near;
            let ellipse = tilted_ellipse(3.0, 1.0, domain(start, OSCULATION + far));
            let result = solve(&ellipse, &whole, tol());
            expect(&what, &result, 0.0, &[(start, Tangent)]);
            let result = solve(&ellipse, &between(OSCULATION - 0.3 * SIDE, 0.55), tol());
            expect(&what, &result, 1e-5, &[(OSCULATION + peak, Tangent)]);

            let end = OSCULATION + near;
            let ellipse = tilted_ellipse(3.0, 1.0, domain(OSCULATION - far, end));
            let result = solve(&ellipse, &whole, tol());
            expect(&what, &result, 0.0, &[(end, Tangent)]);
            let result = solve(&ellipse, &between(0.45, OSCULATION + 0.3 * SIDE), tol());
            expect(&what, &result, 1e-5, &[(OSCULATION - peak, Tangent)]);
        }
    }
}

#[test]
fn an_end_past_the_wall_and_off_the_patch_leaves_the_deepest_dip() {
    // To first order the distance is `5 + (0.5 - cos t + p sin t + cos 2t)`
    // tolerances: two dips past the wall and a peak between them, all within
    // the tolerance. The arc starts, or ends, past the wall.
    for sign in [1.0, -1.0] {
        let height = |t: f64| 0.3 * t.sin() - t.cos() + (2.0 * t).cos();
        let deepest = (-2000..0)
            .map(|i| f64::from(i) * 1e-3)
            .min_by(|a, b| height(*a).total_cmp(&height(*b)))
            .unwrap();
        let centre = [-LINEAR, sign * 0.3 * LINEAR, 0.0];
        let f = frame(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let (a, b) = (5.0 + 1.5 * LINEAR, 5.0 - 0.5 * LINEAR);
        let span = |near: f64, far: f64| {
            range((sign * near).min(sign * far), (sign * near).max(sign * far))
        };
        let ellipse = Ellipse::new(f, a, b, span(-1.7, 3.0), tol()).unwrap();
        let about = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let wall = cylinder(about, 5.0, span(-1.65, 3.0), (-1.0, 1.0));
        let result = solve(&ellipse, &wall, tol());
        expect("deepest", &result, 2e-3, &[(sign * deepest, Tangent)]);
    }
}

#[test]
fn a_nearest_approach_beside_an_end_off_the_patch_is_a_touch() {
    // The wall is moved in, so that the ellipse crosses it once, 0.011 before
    // `OSCULATION`, is 4e-7 outside it there and then comes as near as 1e-7.
    let (split, side) = (4e-5, SIDE * 40.0_f64.sqrt());
    let ellipse = tilted_ellipse(3.0, 1.0, domain(OSCULATION, 1.0));
    let result = solve(&ellipse, &osculating_patch(split, -4e-7, (0.0, 0.9)), tol());
    expect("on the patch", &result, 0.0, &[(OSCULATION, Tangent)]);
    let v = ((OSCULATION + 0.1 * side).sin(), 0.9);
    let result = solve(&ellipse, &osculating_patch(split, -4e-7, v), tol());
    let at = OSCULATION + side / 3.0_f64.sqrt();
    expect("off the patch", &result, 1e-4, &[(at, Tangent)]);
}

/// Checks an arc of nearly a turn whose two ends are in one band but apart:
/// the touch at `touch` is after its start, and the crossing `half` before the
/// touch is before its end.
fn check_both_ends_in_one_band(
    what: &str,
    arc: &dyn Curve,
    (touch, half): (f64, f64),
    patch: impl Fn(f64) -> Box<dyn Surface>,
) {
    let (start, end) = (arc.domain().start(), arc.domain().end());
    let whole = solve(arc, &*patch(touch + 1.0), tol());
    expect(what, &whole, 0.0, &[(start, Tangent), (end, Transversal)]);
    let cut = solve(arc, &*patch(touch - 0.8 * half), tol());
    let crossing = touch + TAU - half;
    expect(what, &cut, 1e-8, &[(crossing, Transversal)]);
}

#[test]
fn an_arc_with_both_ends_in_one_band_keeps_the_crossing_before_its_end() {
    let dip = 0.5 * LINEAR;
    let ends = |touch: f64, half: f64| domain(touch - 0.3 * half, touch + TAU - 0.6 * half);

    let half = (1.0 - dip).acos();
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let arc = Circle::new(f, 1.0, ends(FRAC_PI_2, half), tol()).unwrap();
    check_both_ends_in_one_band("plane", &arc, (FRAC_PI_2, half), |to| {
        let f = frame([0.0, 0.0, dip - 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        Box::new(plane(f, (to.cos(), 2.0), (-1.0, 1.0)))
    });

    // `d^2 = 13 + 12 cos t`, seen along the axis.
    let radius = 5.0 - dip;
    let half = ((radius * radius - 13.0) / 12.0).acos();
    let f = frame([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let arc = Circle::new(f, 3.0, ends(0.0, half), tol()).unwrap();
    check_both_ends_in_one_band("cylinder", &arc, (0.0, half), |to| {
        let angle = (3.0 * to.sin()).atan2(2.0 + 3.0 * to.cos());
        let about = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        Box::new(cylinder(about, radius, range(-1.0, angle), (-1.0, 1.0)))
    });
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

/// How far `two_dips(level)` is outside a wall of radius 5, in tolerances and
/// to first order: a dip near -1.3, a shallower one near 1.3 and a peak
/// between them, all within the tolerance.
fn dips(level: f64, t: f64) -> f64 {
    level - t.cos() + 0.3 * t.sin() + (2.0 * t).cos()
}

/// The zero of `f`, which has opposite signs at `low` and `high`.
fn zero(f: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    assert!(f(low) * f(high) < 0.0);
    for _ in 0..60 {
        let mid = 0.5 * (low + high);
        if f(mid) * f(low) > 0.0 {
            low = mid;
        } else {
            high = mid;
        }
    }
    low
}

fn deeper_dip() -> f64 {
    let slope = |t: f64| t.sin() + 0.3 * t.cos() - 2.0 * (2.0 * t).sin();
    zero(slope, -1.6, -1.0)
}

/// An arc past two dips, run backwards if `sign` is negative, so that `near`
/// is its start or its end.
fn two_dips(level: f64, sign: f64, near: f64, far: f64) -> Ellipse {
    let centre = [-LINEAR, sign * 0.3 * LINEAR, 0.0];
    let f = frame(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (a, b) = (5.0 + (level + 1.0) * LINEAR, 5.0 + (level - 1.0) * LINEAR);
    Ellipse::new(f, a, b, mirrored(sign, near, far), tol()).unwrap()
}

fn wall_past_dips(sign: f64, near: f64, far: f64) -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, 5.0, mirrored(sign, near, far), (-1.0, 1.0))
}

fn mirrored(sign: f64, near: f64, far: f64) -> ParameterRange {
    let (near, far) = (sign * near, sign * far);
    range(near.min(far), near.max(far))
}

#[test]
fn a_dip_beside_an_end_does_not_hide_the_crossing_when_a_deeper_one_is_past_the_end() {
    // The arc starts past the deeper dip, inside the wall. It leaves once, or
    // leaves, comes back and leaves in the shallower dip.
    let once = zero(|t| dips(0.9, t), -1.0, 0.0);
    let back = zero(|t| dips(0.5, t), 0.0, 1.3);
    for (level, crossing) in [(0.9, once), (0.5, back)] {
        for sign in [1.0, -1.0] {
            let what = format!("level {level}, sign {sign}");
            let arc = two_dips(level, sign, -1.0, 3.0);
            for far in [1.0, 3.1] {
                let result = solve(&arc, &wall_past_dips(sign, -0.9, far), tol());
                expect(&what, &result, 1e-5, &[(sign * crossing, Transversal)]);
            }
            let result = solve(&arc, &wall_past_dips(sign, -3.1, 3.1), tol());
            expect(&what, &result, 0.0, &[(-sign, Transversal)]);
        }
    }
}

#[test]
fn a_stretch_is_a_touch_from_an_end_before_its_nearest_approach_and_not_after() {
    for (off, contact) in [(-1e-3, Tangent), (1e-3, Transversal)] {
        for sign in [1.0, -1.0] {
            let near = deeper_dip() + off;
            let arc = two_dips(0.9, sign, near, 3.0);
            let result = solve(&arc, &wall_past_dips(sign, -3.1, 3.1), tol());
            let what = format!("{off} from the approach, sign {sign}");
            expect(&what, &result, 0.0, &[(sign * near, contact)]);
        }
    }
}

#[test]
fn a_nearest_approach_beside_one_end_does_not_make_the_part_beside_the_other_a_touch() {
    // Both ends of an arc of nearly a turn are on the stretch. The deeper dip
    // is beside the far end, and the shallower one and a crossing beside the
    // near end.
    let crossing = zero(|t| dips(0.9, t), -1.0, 0.0);
    let (near, far) = (-1.0, deeper_dip() + 0.1 + TAU);
    for sign in [1.0, -1.0] {
        let arc = two_dips(0.9, sign, near, far);
        let sorted = |a: (f64, Contact), b: (f64, Contact)| {
            let mut points = [(sign * a.0, a.1), (sign * b.0, b.1)];
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            points
        };
        let what = format!("sign {sign}");
        let result = solve(&arc, &cylinder_of(5.0), tol());
        let ends = sorted((near, Transversal), (far, Tangent));
        expect(&what, &result, 0.0, &ends);
        let cut = wall_past_dips(sign, -0.9, deeper_dip() + 0.05 + TAU);
        let result = solve(&arc, &cut, tol());
        let inner = sorted((crossing, Transversal), (deeper_dip() + TAU, Tangent));
        expect(&what, &result, 1e-5, &inner);
    }
}

#[test]
fn a_seam_a_rounding_error_from_the_tolerance_is_one_point_with_the_crossing_beside_it() {
    // The seam is one tolerance from the carrier, before or after a crossing.
    // The two ends are the same point to a rounding error, so one may be
    // within the tolerance and the other not.
    let mut random = Stream(0x1234_5678_9ABC_DEF1);
    let (a, b) = HUGGING;
    let level = |r: f64| ((r - b) * (r + b) / ((a - b) * (a + b))).sqrt().acos();
    let slope: f64 = 1e-5;
    for case in 0..4000 {
        let origin = Point3::new(0.0, 0.0, 0.0) + random.vector() * 20.0;
        let Ok(f) = Frame::new(origin, random.vector(), random.vector(), tol()) else {
            continue;
        };
        let jitter = 1e-12 * random.next();
        for side in [1.0, -1.0] {
            let seam = level(3.0 + side * LINEAR) + jitter;
            let normal = f.z_axis() * TILT.cos() - f.y_axis() * TILT.sin();
            let tilted = Frame::new(origin, normal, f.x_axis(), tol()).unwrap();
            let turn = domain(seam, seam + TAU);
            let ellipse = Ellipse::new(tilted, a, b / TILT.cos(), turn, tol()).unwrap();
            let wall = cylinder(f, 3.0, ParameterRange::FULL_TURN, (-10.0, 10.0));
            let result = solve(&ellipse, &wall, tol());
            let contacts: Vec<_> = result.points().iter().map(|p| p.contact).collect();
            assert_eq!(contacts, [Transversal; 4], "ellipse {case}: {result:?}");

            let seam = side * (LINEAR / slope.sin()).asin() + jitter;
            let normal = f.z_axis() * slope.cos() - f.y_axis() * slope.sin();
            let tilted = Frame::new(origin, normal, f.x_axis(), tol()).unwrap();
            let circle = Circle::new(tilted, 1.0, domain(seam, seam + TAU), tol()).unwrap();
            let floor = plane(f, (-2.0, 2.0), (-2.0, 2.0));
            let result = solve(&circle, &floor, tol());
            let contacts: Vec<_> = result.points().iter().map(|p| p.contact).collect();
            assert_eq!(contacts, [Transversal; 2], "circle {case}: {result:?}");
        }
    }
}

#[test]
fn the_seam_of_an_arc_just_short_of_a_turn_is_at_the_end_that_is_within_the_tolerance() {
    // The circle crosses the plane `y = 0` at a right angle at every half turn,
    // so an end is as far from it as from the crossing.
    let floor = plane(
        frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        (-2.0, 2.0),
        (-1.0, 1.0),
    );
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let points = |start: f64, short: f64| {
        let (start, end) = (start * LINEAR, TAU + (start - short) * LINEAR);
        let arc = Circle::new(f, 1.0, range(start, end), tol()).unwrap();
        (start, end, solve(&arc, &floor, tol()))
    };
    let half = (PI, Transversal);
    let (start, _, both) = points(-0.3, 0.6);
    expect("both ends", &both, 1e-9, &[(start, Transversal), half]);
    let (_, end, last) = points(1.2, 0.8);
    expect("the end", &last, 1e-9, &[half, (end, Transversal)]);
    let (start, _, first) = points(-0.4, 0.8);
    expect("the start", &first, 1e-9, &[(start, Transversal), half]);
}

#[test]
fn a_touch_a_rounding_error_from_the_tolerance_is_one_point_with_the_end_beside_it() {
    // Past the start the circle peaks one tolerance outside the carrier, and
    // crosses it after that. If the peak is within the tolerance the start
    // stands for all of it, and if not the crossing is a point of its own. The
    // plane's circle peaks at `top`, not at 0: there, the height worked out
    // from the angle and from the radius could be the same bits.
    let top: f64 = 0.7;
    let mut random = Stream(0x0F1E_2D3C_4B5A_6978);
    let mut counts = [0; 2];
    for case in 0..4000 {
        let origin = Point3::new(0.0, 0.0, 0.0) + random.vector() * 20.0;
        let Ok(f) = Frame::new(origin, random.vector(), random.vector(), tol()) else {
            continue;
        };
        let peak = LINEAR * (1.0 + 1e-9 * random.next());
        let start = -1e-6 * (2.0 + random.next());
        let mut check = |what: &str, circle: Circle, carrier: &dyn Surface| {
            let result = solve(&circle, carrier, tol());
            let points = result.points();
            let contacts: Vec<_> = points.iter().map(|p| p.contact).collect();
            let expected = [Tangent, Transversal];
            let known = contacts == expected || contacts == expected[..1];
            assert!(known, "{what} {case}: {result:?}");
            assert_eq!(
                points[0].parameter,
                circle.domain().start(),
                "{what} {case}"
            );
            counts[points.len() - 1] += 1;
        };

        let centre = origin + f.x_axis() * 2.0;
        let about = Frame::new(centre, f.z_axis(), f.x_axis(), tol()).unwrap();
        let circle = Circle::new(about, 3.0, range(start, 1.0), tol()).unwrap();
        let wall = cylinder(f, 5.0 - peak, ParameterRange::FULL_TURN, (-10.0, 10.0));
        check("cylinder", circle, &wall);

        let centre = origin - f.z_axis() * (3.0 - peak);
        let zero = f.z_axis() * top.cos() + f.y_axis() * top.sin();
        let upright = Frame::new(centre, f.x_axis(), zero, tol()).unwrap();
        let arc = range(top + start, top + 1.0);
        let circle = Circle::new(upright, 3.0, arc, tol()).unwrap();
        check("plane", circle, &plane(f, (-10.0, 10.0), (-10.0, 10.0)));
    }
    assert!(counts.iter().all(|&n| n > 1000), "{counts:?}");
}

#[test]
fn the_far_end_of_an_arc_just_short_of_a_turn_stands_for_the_seam_if_only_it_is_on_the_patch() {
    // The plane is so shallow that both ends are within the tolerance of it,
    // and the patch ends 1.2 tolerances before the start and 0.4 before the
    // far end. The crossing at 0 is past the edge as well.
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let start: f64 = -0.05;
    let end = start + TAU - 0.8 * LINEAR;
    let arc = Circle::new(f, 1.0, range(start, end), tol()).unwrap();
    let shallow = frame([0.0; 3], [0.0, -1e-5, 1.0], [1.0, 0.0, 0.0]);
    let floor = plane(shallow, (0.0, 2.0), (-2.0, start.sin() - 1.2 * LINEAR));
    let result = solve(&arc, &floor, tol());
    expect("the end", &result, 0.0, &[(end, Transversal)]);
}
