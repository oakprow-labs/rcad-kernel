//! Planar profiles, part 2: signed areas, orientation, reversal.
//!
//! Expected areas come from how the input was built: rectangles `a b`, circles
//! `pi R^2`, a slot `2 r l + pi r^2`, an ellipse `pi a b` (an exact rational
//! spline made by scaling the control points of a spline circle along one
//! axis), plates minus their holes. Only the public API is used.

use crate::profile_support as support;

use geometry::{Circle, Curve, Winding};
use nurbs::NurbsCurve;
use rcad_construct::{Profile, ProfileCurve, ProfileEdge};
use std::f64::consts::PI;
use support::*;

fn make(curves: Vec<ProfileCurve>, holes: Vec<Vec<ProfileCurve>>) -> Profile {
    Profile::new(curves, holes, tol().angular(), tol()).unwrap()
}

fn along_normal(place: &Place) -> bool {
    dot(place.normal(), canonical(place.normal())) > 0.0
}

fn places(k: f64) -> Vec<(&'static str, Place)> {
    vec![
        ("xy", place_xy()),
        ("tilted", place_tilted(k)),
        ("flipped", place_flipped(k)),
        ("x", place_x(k)),
    ]
}

/// `curves`, built counterclockwise about `place`'s z, as a loop that is
/// counterclockwise about the profile's normal (the sign rule's).
fn ccw_n(place: &Place, curves: Vec<ProfileCurve>) -> Vec<ProfileCurve> {
    wound(curves, along_normal(place))
}

/// The same, clockwise about the profile's normal.
fn cw_n(place: &Place, curves: Vec<ProfileCurve>) -> Vec<ProfileCurve> {
    wound(curves, !along_normal(place))
}

fn circle_of(c: &ProfileCurve) -> Circle {
    match c {
        ProfileCurve::Circle(c) => *c,
        _ => panic!("not a circle"),
    }
}

/// Outer 6k x 4k rectangle, holes clockwise about the profile's normal.
fn plate(place: &Place, k: f64, holes: &[&str]) -> (Vec<ProfileCurve>, Vec<Vec<ProfileCurve>>) {
    let outer = ccw_n(
        place,
        poly(
            place,
            &[
                (0.0, 0.0),
                (6.0 * k, 0.0),
                (6.0 * k, 4.0 * k),
                (0.0, 4.0 * k),
            ],
        ),
    );
    let holes = holes
        .iter()
        .map(|h| match *h {
            "circle" => cw_n(
                place,
                vec![full_circle(place, (1.5 * k, 2.0 * k), 0.5 * k, false)],
            ),
            "rect" => cw_n(
                place,
                poly(
                    place,
                    &[
                        (3.5 * k, 1.5 * k),
                        (5.0 * k, 1.5 * k),
                        (5.0 * k, 2.5 * k),
                        (3.5 * k, 2.5 * k),
                    ],
                ),
            ),
            "spline" => cw_n(
                place,
                spline_loop(&place_shift(place, 2.0 * k, 0.5 * k), 0.2 * k, true),
            ),
            other => panic!("unknown hole {other}"),
        })
        .collect();
    (outer, holes)
}

fn place_shift(place: &Place, u: f64, v: f64) -> Place {
    Place {
        frame: geometry::Frame::new(place.pt(u, v), place.normal(), place.frame.x_axis(), tol())
            .unwrap(),
    }
}

/// The area of the plate `plate(place, k, holes)` in closed form.
fn plate_area(k: f64, holes: &[&str]) -> f64 {
    let mut a = 24.0 * k * k;
    for h in holes {
        a -= match *h {
            "circle" => PI * 0.25 * k * k,
            "rect" => 1.5 * k * k,
            // the loop's own area is computed by the same code; see below
            "spline" => return f64::NAN,
            _ => unreachable!(),
        };
    }
    a
}

// --------------------------------------------------------- 9. closed forms

#[test]
fn rectangle_area_is_a_times_b() {
    for (pn, place) in places(1.0) {
        for (a, b) in [(3.0, 2.0), (3.5, 2.25), (0.5, 100.0)] {
            let profile = make(ccw_n(&place, rect_ccw_of(&place, a, b)), vec![]);
            assert_rel(profile.outer().area(), a * b, 1e-13, pn);
            assert_rel(profile.area(), a * b, 1e-13, pn);
            assert!(profile.holes().is_empty());
        }
    }
}

fn rect_ccw_of(place: &Place, a: f64, b: f64) -> Vec<ProfileCurve> {
    rect_ccw(place, a, b)
}

#[test]
fn pentagon_area_is_the_exact_rational_twenty() {
    // Pentagon (0,0) (4,0) (5,3) (2,5) (-1,2); shoelace in Python Fractions:
    // sum(x_i y_j - x_j y_i) / 2 = 20 exactly.
    let pts = [(0.0, 0.0), (4.0, 0.0), (5.0, 3.0), (2.0, 5.0), (-1.0, 2.0)];
    for (pn, place) in places(1.0) {
        let profile = make(ccw_n(&place, poly(&place, &pts)), vec![]);
        assert_rel(profile.outer().area(), 20.0, 1e-13, pn);
    }
    // In the world's XY plane the coordinates are exact and so is the result.
    let xy = place_xy();
    let profile = make(poly(&xy, &pts), vec![]);
    assert_close(profile.outer().area(), 20.0, 1e-13 * 20.0, "xy");
}

#[test]
fn circle_area_is_pi_r_squared_as_a_circle_and_as_a_spline() {
    for (pn, place) in places(1.0) {
        for r in [0.5, 2.5, 100.0] {
            let circle = circle_of(&full_circle(&place, (0.0, 0.0), r, !along_normal(&place)));
            let exact = PI * r * r;
            let as_circle = make(vec![ProfileCurve::Circle(circle)], vec![]);
            assert_rel(
                as_circle.outer().area(),
                exact,
                1e-13,
                &format!("{pn} circle r={r}"),
            );
            let spline = NurbsCurve::from_circle(&circle).unwrap();
            let as_spline = make(vec![ProfileCurve::Spline(spline)], vec![]);
            assert_rel(
                as_spline.outer().area(),
                exact,
                1e-12,
                &format!("{pn} spline r={r}"),
            );
        }
    }
}

#[test]
fn ellipse_area_is_pi_a_b_for_a_rational_spline() {
    for (pn, place) in places(1.0) {
        for (r, k) in [(2.0, 1.5), (1.0, 2.5)] {
            let centre = place.pt(1.0, -0.5);
            let circle = circle_of(&arc(
                &place,
                (1.0, -0.5),
                r,
                0.0,
                2.0 * PI,
                !along_normal(&place),
            ));
            let s = NurbsCurve::from_circle(&circle).unwrap();
            let x = place.frame.x_axis();
            let pts: Vec<_> = s
                .control_points()
                .iter()
                .map(|&p| p + x * ((k - 1.0) * dot(p - centre, x)))
                .collect();
            let ellipse = NurbsCurve::new(s.knots().clone(), pts, s.weights().to_vec()).unwrap();
            let profile = make(vec![ProfileCurve::Spline(ellipse)], vec![]);
            // Semi-axes r k and r.
            assert_rel(
                profile.outer().area(),
                PI * (r * k) * r,
                1e-12,
                &format!("{pn} r={r} k={k}"),
            );
        }
    }
}

#[test]
fn slot_area_is_two_r_l_plus_pi_r_squared() {
    for (pn, place) in places(1.0) {
        for (l, r) in [(4.0, 1.5), (0.5, 3.0), (20.0, 0.25)] {
            let profile = make(ccw_n(&place, slot_ccw(&place, l, r)), vec![]);
            assert_rel(
                profile.outer().area(),
                2.0 * r * l + PI * r * r,
                1e-13,
                &format!("{pn} l={l} r={r}"),
            );
        }
    }
}

#[test]
fn annulus_has_a_positive_outer_a_negative_hole_and_the_net_between() {
    for (pn, place) in places(1.0) {
        let (big, small) = (3.0, 1.0);
        let outer = cw_n_free(&place, big, false);
        let hole = cw_n_free(&place, small, true);
        let profile = make(outer, vec![hole]);
        assert_rel(profile.outer().area(), PI * big * big, 1e-13, pn);
        assert!(profile.outer().area() > 0.0);
        assert_rel(profile.holes()[0].area(), -PI * small * small, 1e-13, pn);
        assert!(profile.holes()[0].area() < 0.0);
        assert_rel(profile.area(), PI * (big * big - small * small), 1e-13, pn);
        assert!(!profile.outer().reversed(), "{pn}");
        assert!(!profile.holes()[0].reversed(), "{pn}");
        check_pcurves(&profile, 1e2);
    }
}

/// A full circle of radius `r` about the origin of `place`, with its axis along
/// the profile's normal (outer) or against it (`hole`).
fn cw_n_free(place: &Place, r: f64, hole: bool) -> Vec<ProfileCurve> {
    // Axis +z of the placement is along the profile's normal iff along_normal.
    let flip = along_normal(place) == hole;
    vec![full_circle(place, (0.0, 0.0), r, flip)]
}

#[test]
fn plate_with_holes_has_the_outer_area_minus_the_holes() {
    for (pn, place) in places(1.0) {
        for holes in [vec!["circle"], vec!["rect"], vec!["circle", "rect"]] {
            let (o, h) = plate(&place, 1.0, &holes);
            let profile = make(o, h);
            assert_rel(profile.outer().area(), 24.0, 1e-13, pn);
            let want = plate_area(1.0, &holes);
            assert_rel(profile.area(), want, 1e-13, &format!("{pn} {holes:?}"));
            let sum: f64 = profile.holes().iter().map(|h| h.area()).sum();
            assert_rel(profile.area(), profile.outer().area() + sum, 1e-14, pn);
            assert!(profile.holes().iter().all(|h| h.area() < 0.0), "{pn}");
        }
    }
}

// ------------------------------------------------------- 10. orientation

fn outer_shapes(place: &Place) -> Vec<(&'static str, Vec<ProfileCurve>)> {
    vec![
        ("rectangle", rect_ccw(place, 3.0, 2.0)),
        ("slot", slot_ccw(place, 4.0, 1.5)),
        ("spline loop", spline_loop(place, 1.0, true)),
        ("mixed", mixed_ccw(place, 1.0)),
    ]
}

fn shape(place: &Place, name: &str) -> Vec<ProfileCurve> {
    outer_shapes(place)
        .into_iter()
        .find(|(n, _)| *n == name)
        .unwrap()
        .1
}

const NAMES: [&str; 4] = ["rectangle", "slot", "spline loop", "mixed"];

/// `stored` is the reverse of the input loop `input`: edges in reverse order,
/// sources descending, each curve run the other way.
#[track_caller]
fn assert_is_reverse_of(
    stored: &rcad_construct::ProfileLoop,
    input: &[ProfileCurve],
    scale: f64,
    what: &str,
) {
    let n = input.len();
    assert!(stored.reversed(), "{what}: reversed()");
    assert_eq!(stored.edges().len(), n, "{what}");
    let want: Vec<usize> = (0..n).rev().collect();
    assert_eq!(stored.sources(), &want[..], "{what}: sources");
    for (i, e) in stored.edges().iter().enumerate() {
        let src = &input[n - 1 - i];
        match (e, src) {
            (ProfileEdge::Line { curve, .. }, ProfileCurve::Line(l)) => {
                let d = l.domain();
                assert_eq!(
                    curve.domain(),
                    range(-d.end(), -d.start()),
                    "{what} edge {i}"
                );
                for t in params(d, 32) {
                    let (p, q) = (curve.evaluate(-t).unwrap(), l.evaluate(t).unwrap());
                    if l.direction().x.abs() == 1.0 || l.direction().y.abs() == 1.0 {
                        // Axis-aligned: renormalizing the negated direction is exact.
                        assert_eq!(
                            p, q,
                            "{what} edge {i}: line at -t is the input's at t, bit for bit"
                        );
                    } else {
                        // Line::new normalizes the negated direction again, which
                        // can move a component by one rounding.
                        assert!(
                            dist(p, q) <= 3e-14,
                            "{what} edge {i} t={t}: {:e}",
                            dist(p, q)
                        );
                    }
                }
            }
            (ProfileEdge::Circle { curve, .. }, ProfileCurve::Circle(c)) => {
                let d = c.domain();
                assert_eq!(
                    curve.domain(),
                    range(-d.end(), -d.start()),
                    "{what} edge {i}"
                );
                assert_close(curve.radius(), c.radius(), 0.0, what);
                for t in params(d, 32) {
                    let (p, q) = (curve.evaluate(-t).unwrap(), c.evaluate(t).unwrap());
                    assert!(
                        dist(p, q) <= 1e-12 * scale,
                        "{what} edge {i} t={t}: {:e}",
                        dist(p, q)
                    );
                }
            }
            (ProfileEdge::Spline { curve, .. }, ProfileCurve::Spline(s)) => {
                let d = s.domain();
                assert_eq!(curve.domain(), d, "{what} edge {i}: same domain");
                for t in params(d, 32) {
                    let tt = (d.start() + d.end() - t).clamp(d.start(), d.end());
                    let (p, q) = (curve.evaluate(tt).unwrap(), s.evaluate(t).unwrap());
                    assert!(
                        dist(p, q) <= 1e-12 * scale,
                        "{what} edge {i} t={t}: {:e}",
                        dist(p, q)
                    );
                }
            }
            _ => panic!("{what} edge {i}: the kind changed"),
        }
    }
}

#[test]
fn counterclockwise_outer_is_kept_as_given() {
    for (pn, place) in places(1.0) {
        for name in NAMES {
            let input = ccw_n(&place, shape(&place, name));
            let reference = ccw_n(&place, shape(&place, name));
            let profile = make(input, vec![]);
            let l = profile.outer();
            assert!(l.area() > 0.0, "{pn} {name}");
            assert!(!l.reversed(), "{pn} {name}");
            let want: Vec<usize> = (0..reference.len()).collect();
            assert_eq!(l.sources(), &want[..], "{pn} {name}");
            for (e, r) in l.edges().iter().zip(&reference) {
                match (e, r) {
                    (ProfileEdge::Line { curve, .. }, ProfileCurve::Line(x)) => {
                        assert_eq!(curve, x)
                    }
                    (ProfileEdge::Circle { curve, .. }, ProfileCurve::Circle(x)) => {
                        assert_eq!(curve, x)
                    }
                    (ProfileEdge::Spline { curve, .. }, ProfileCurve::Spline(x)) => {
                        assert_eq!(curve, x)
                    }
                    _ => panic!("{pn} {name}: kind changed"),
                }
            }
            check_pcurves(&profile, 1e2);
        }
    }
}

#[test]
fn clockwise_outer_is_reversed_curve_by_curve() {
    for (pn, place) in places(1.0) {
        for name in NAMES {
            let input = cw_n(&place, shape(&place, name));
            let reference = cw_n(&place, shape(&place, name));
            let profile = make(input, vec![]);
            assert!(profile.outer().area() > 0.0, "{pn} {name}");
            assert_is_reverse_of(profile.outer(), &reference, 1e2, &format!("{pn} {name}"));
            // (13) the p-curve oracle still holds after the reversal.
            check_pcurves(&profile, 1e2);
        }
    }
}

#[test]
fn reversed_circles_wind_counterclockwise_about_the_normal() {
    for (pn, place) in places(1.0) {
        let profile = make(cw_n(&place, slot_ccw(&place, 4.0, 1.5)), vec![]);
        let mut seen = 0;
        for e in profile.outer().edges() {
            if let ProfileEdge::Circle { curve, pcurve } = e {
                seen += 1;
                assert!(
                    dot(curve.frame().z_axis(), profile.frame().z_axis()) > 0.0,
                    "{pn}"
                );
                assert_eq!(pcurve.winding(), Winding::CounterClockwise, "{pn}");
            }
        }
        assert_eq!(seen, 2, "{pn}");
    }
}

#[test]
fn holes_are_reversed_only_when_counterclockwise() {
    for (pn, place) in places(1.0) {
        for hole in ["circle", "rect", "spline"] {
            for given_ccw in [false, true] {
                let build = |ccw: bool| {
                    let (o, mut h) = plate(&place, 1.0, &[hole]);
                    // `plate` gives the hole clockwise about the normal.
                    if ccw {
                        h[0] = reverse_loop(&h[0]);
                    }
                    (o, h)
                };
                let (o, h) = build(given_ccw);
                let (_, reference) = build(given_ccw);
                let profile = make(o, h);
                let l = &profile.holes()[0];
                assert!(l.area() < 0.0, "{pn} {hole} ccw={given_ccw}");
                assert!(!profile.outer().reversed(), "{pn} {hole}");
                if given_ccw {
                    assert_is_reverse_of(l, &reference[0], 1e2, &format!("{pn} {hole}"));
                } else {
                    assert!(!l.reversed(), "{pn} {hole}");
                    let want: Vec<usize> = (0..reference[0].len()).collect();
                    assert_eq!(l.sources(), &want[..], "{pn} {hole}");
                }
                check_pcurves(&profile, 1e2);
            }
        }
    }
}

#[test]
fn outer_and_holes_can_each_be_given_either_way() {
    let place = place_tilted(1.0);
    for outer_ccw in [true, false] {
        for h1_ccw in [true, false] {
            for h2_ccw in [true, false] {
                let (o, mut h) = plate(&place, 1.0, &["circle", "rect"]);
                let o = if outer_ccw { o } else { reverse_loop(&o) };
                if h1_ccw {
                    h[0] = reverse_loop(&h[0]);
                }
                if h2_ccw {
                    h[1] = reverse_loop(&h[1]);
                }
                let profile = make(o, h);
                assert!(profile.outer().area() > 0.0);
                assert_eq!(profile.outer().reversed(), !outer_ccw);
                assert_eq!(profile.holes()[0].reversed(), h1_ccw);
                assert_eq!(profile.holes()[1].reversed(), h2_ccw);
                assert!(profile.holes().iter().all(|h| h.area() < 0.0));
                assert_rel(profile.area(), 24.0 - PI * 0.25 - 1.5, 1e-13, "net");
                check_pcurves(&profile, 1e2);
            }
        }
    }
}

// ------------------------------------------------------------ 11. symmetry

#[test]
fn a_profile_and_its_fully_reversed_input_agree() {
    for (pn, place) in places(1.0) {
        let cases: Vec<(&str, Vec<&str>)> = vec![
            ("rectangle", vec![]),
            ("slot", vec![]),
            ("spline loop", vec![]),
            ("mixed", vec![]),
            ("plate", vec!["circle", "rect", "spline"]),
        ];
        for (name, holes) in cases {
            let build = || {
                if name == "plate" {
                    plate(&place, 1.0, &holes)
                } else {
                    (ccw_n(&place, shape(&place, name)), vec![])
                }
            };
            let (o, h) = build();
            let a = make(o, h);
            let (o, h) = build();
            let ro = reverse_loop(&o);
            let rh: Vec<_> = h.iter().map(|l| reverse_loop(l)).collect();
            let b = make(ro, rh);
            let what = format!("{pn} {name}");
            assert_rel(a.outer().area(), b.outer().area(), 1e-13, &what);
            assert_rel(a.area(), b.area(), 1e-13, &what);
            assert_eq!(a.holes().len(), b.holes().len(), "{what}");
            assert!(a.outer().area() > 0.0 && b.outer().area() > 0.0, "{what}");
            assert!(
                same_points(&loop_points(a.outer()), &loop_points(b.outer()), 1e-10),
                "{what}: outer point sets differ"
            );
            for (i, (x, y)) in a.holes().iter().zip(b.holes()).enumerate() {
                assert_rel(x.area(), y.area(), 1e-13, &what);
                assert!(x.area() < 0.0 && y.area() < 0.0);
                assert!(
                    same_points(&loop_points(x), &loop_points(y), 1e-10),
                    "{what}: hole {i} point sets differ"
                );
            }
            // The normals agree too (the sign rule does not look at the winding).
            assert!(
                a.frame().z_axis().cross(b.frame().z_axis()).length() < 1e-14,
                "{what}"
            );
            assert!(dot(a.frame().z_axis(), b.frame().z_axis()) > 0.0, "{what}");
            check_pcurves(&b, 1e2);
        }
    }
}

// ------------------------------------------------------------ 12. invariance

fn area_of(place: &Place, k: f64, name: &str) -> f64 {
    let curves = match name {
        "rectangle" => rect_ccw(place, 3.0 * k, 2.0 * k),
        "slot" => slot_ccw(place, 4.0 * k, 1.5 * k),
        "spline loop" => spline_loop(place, k, true),
        "mixed" => mixed_ccw(place, k),
        "plate" => {
            let (o, h) = plate(place, k, &["circle", "rect", "spline"]);
            return make(o, h).area();
        }
        _ => unreachable!(),
    };
    make(ccw_n(place, curves), vec![]).area()
}

const ALL: [&str; 5] = ["rectangle", "slot", "spline loop", "mixed", "plate"];

#[test]
fn area_is_unchanged_by_rigid_motion() {
    for name in ALL {
        let base = area_of(&place_xy(), 1.0, name);
        for (pn, place) in places(1.0) {
            assert_rel(
                area_of(&place, 1.0, name),
                base,
                1e-12,
                &format!("{pn} {name}"),
            );
        }
    }
}

#[test]
fn area_is_unchanged_by_cyclic_rotation_of_the_loop() {
    for (pn, place) in places(1.0) {
        for name in ["rectangle", "slot", "mixed"] {
            let n = shape(&place, name).len();
            let base = make(ccw_n(&place, shape(&place, name)), vec![]).area();
            for k in 1..n {
                let mut c = ccw_n(&place, shape(&place, name));
                c.rotate_left(k);
                let area = make(c, vec![]).area();
                assert_rel(area, base, 1e-13, &format!("{pn} {name} k={k}"));
            }
        }
        // The plate's outer rotated, with its holes.
        let (o, h) = plate(&place, 1.0, &["circle", "rect"]);
        let base = make(o, h).area();
        for k in 1..4 {
            let (mut o, h) = plate(&place, 1.0, &["circle", "rect"]);
            o.rotate_left(k);
            assert_rel(make(o, h).area(), base, 1e-13, &format!("{pn} plate k={k}"));
        }
    }
}

#[test]
fn area_scales_with_the_square_of_the_size() {
    for name in ALL {
        let base = area_of(&place_tilted(1.0), 1.0, name);
        for k in [1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3, 1e4] {
            let a = area_of(&place_tilted(k), k, name);
            assert_rel(a, base * k * k, 1e-12, &format!("{name} k={k}"));
        }
    }
}

#[test]
fn closed_form_area_scales_with_the_square_of_the_size_too() {
    for k in [1e-2, 1.0, 1e4] {
        let place = place_flipped(k);
        let slot = make(ccw_n(&place, slot_ccw(&place, 4.0 * k, 1.5 * k)), vec![]);
        let r = 1.5 * k;
        assert_rel(
            slot.area(),
            2.0 * r * 4.0 * k + PI * r * r,
            1e-12,
            &format!("k={k}"),
        );
        let rect = make(ccw_n(&place, rect_ccw(&place, 3.0 * k, 2.0 * k)), vec![]);
        assert_rel(rect.area(), 6.0 * k * k, 1e-12, &format!("k={k}"));
    }
}
