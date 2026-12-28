//! Planar profiles, part 1: the plane, the p-curves, the kept curve types,
//! creases and holes. Every loop here is counterclockwise about the placement's
//! normal (outer) or clockwise (holes), and the checks do not depend on whether
//! a loop gets reversed later; only `Profile::new`'s public API is used.
//!
//! Oracles come from how the input is built: 2D coordinates in a known
//! placement, so the true normal, the vertices and the projected centres are
//! known without running the code under test.

use crate::profile_support as support;

use geometry::{Curve, Frame, Point3, Vector3, Winding};
use nurbs::NurbsCurve;
use rcad_construct::{Profile, ProfileCurve, ProfileEdge};
use std::f64::consts::{FRAC_PI_2, PI};
use support::*;

fn make(curves: Vec<ProfileCurve>, holes: Vec<Vec<ProfileCurve>>) -> Profile {
    Profile::new(curves, holes, tol().angular(), tol()).unwrap()
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn at(place: &Place, u: f64, v: f64) -> Place {
    Place {
        frame: Frame::new(place.pt(u, v), place.normal(), place.frame.x_axis(), tol()).unwrap(),
    }
}

/// The outer shapes, named, in `place`.
fn shapes(place: &Place) -> Vec<(&'static str, Vec<ProfileCurve>)> {
    vec![
        ("rectangle", rect_ccw(place, 3.0, 2.0)),
        ("slot", slot_ccw(place, 4.0, 1.5)),
        ("spline loop", spline_loop(place, 1.0, true)),
        ("mixed", mixed_ccw(place, 1.0)),
    ]
}

/// Whether the placement's z is already the sign rule's normal, so a loop
/// counterclockwise about it is counterclockwise about the profile's normal.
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

/// An outer 6k x 4k rectangle with the named holes (clockwise).
fn plate(place: &Place, k: f64, holes: &[&str]) -> (Vec<ProfileCurve>, Vec<Vec<ProfileCurve>>) {
    let outer = rect_ccw(place, 6.0 * k, 4.0 * k);
    let holes = holes
        .iter()
        .map(|h| match *h {
            "circle" => vec![full_circle(place, (1.5 * k, 2.0 * k), 0.5 * k, true)],
            "rect" => poly(
                place,
                &[
                    (3.5 * k, 1.5 * k),
                    (3.5 * k, 2.5 * k),
                    (5.0 * k, 2.5 * k),
                    (5.0 * k, 1.5 * k),
                ],
            ),
            "spline" => spline_loop(&at(place, 2.0 * k, 0.5 * k), 0.2 * k, false),
            other => panic!("unknown hole {other}"),
        })
        .collect();
    (outer, holes)
}

// ------------------------------------------------------------ 1. the plane

#[test]
fn plane_is_found_for_every_shape_placement_and_winding() {
    for (pn, place) in places(1.0) {
        for ccw in [true, false] {
            for (sn, _) in shapes(&place) {
                let build = || {
                    let all = shapes(&place);
                    let (_, c) = all.into_iter().find(|(n, _)| *n == sn).unwrap();
                    wound(c, ccw)
                };
                let profile = make(build(), vec![]);
                check_plane(&profile, &place, &build(), 1e2);
                check_pcurves(&profile, 1e2);
                assert!(profile.holes().is_empty(), "{pn} {sn}");
            }
        }
    }
}

#[test]
fn plane_normal_follows_the_sign_rule_whatever_the_winding() {
    // Largest component positive: the flipped placement's own z is mostly
    // negative, so the profile's z is the opposite of the placement's.
    let place = place_flipped(1.0);
    let n = place.normal();
    let profile = make(rect_ccw(&place, 3.0, 2.0), vec![]);
    let z = profile.frame().z_axis();
    assert!(n.cross(z).length() < 1e-14);
    assert!(dot(z, n) < 0.0, "z {z:?} should be opposite to {n:?}");
    assert!(z.z.abs() >= z.x.abs() && z.z.abs() >= z.y.abs());
    assert!(z.z > 0.0, "largest component (z) positive: {z:?}");
}

#[test]
fn xy_profile_gets_the_worlds_frame_exactly_either_way_round() {
    for height in [0.0, 5.0, -3.25] {
        for ccw in [true, false] {
            let place = place([0.0, 0.0, height], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            for (name, c) in shapes(&place) {
                let profile = make(wound(c, ccw), vec![]);
                let f = profile.frame();
                let (z, x, y) = (
                    Vector3::new(0.0, 0.0, 1.0),
                    Vector3::new(1.0, 0.0, 0.0),
                    Vector3::new(0.0, 1.0, 0.0),
                );
                if name == "slot" {
                    // The control points of a half circle are rounded (cos(pi/2)
                    // is not 0), so the normal is (0, 0, 1) only to rounding, and
                    // which world axis the x axis follows then depends on that
                    // rounding: only z is checked.
                    assert!((f.z_axis() - z).length() < 1e-15, "{name} ccw={ccw}");
                    let _ = (x, y);
                } else {
                    assert_eq!(f.z_axis(), z, "{name} ccw={ccw}");
                    assert_eq!(f.x_axis(), x, "{name} ccw={ccw}");
                    assert_eq!(f.y_axis(), y, "{name} ccw={ccw}");
                }
            }
        }
    }
}

#[test]
fn xy_profile_built_against_the_axis_still_gets_plus_z() {
    // The placement's z points down, so its y axis is the opposite of world y.
    let place = place([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    for ccw in [true, false] {
        let profile = make(wound(rect_ccw(&place, 3.0, 2.0), ccw), vec![]);
        assert_eq!(profile.frame().z_axis(), Vector3::new(0.0, 0.0, 1.0));
    }
}

fn tie_case(corners: &[[f64; 3]], expected: [f64; 3]) {
    let pts: Vec<Point3> = corners
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    for ccw in [true, false] {
        let mut ps = pts.clone();
        if !ccw {
            ps.reverse();
        }
        let curves: Vec<ProfileCurve> = (0..ps.len())
            .map(|i| line(ps[i], ps[(i + 1) % ps.len()]))
            .collect();
        let profile = make(curves, vec![]);
        let z = profile.frame().z_axis();
        for (a, e) in [z.x, z.y, z.z].into_iter().zip(expected) {
            assert!((a - e).abs() < 4e-16, "z {z:?} is not {expected:?}");
        }
    }
}

#[test]
fn sign_rule_tie_between_components_takes_the_first_of_x_y_z() {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    // Plane normal along (1, -1, 0): |x| = |y| tie, x positive.
    tie_case(
        &[
            [0.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [2.0, 2.0, 3.0],
            [0.0, 0.0, 3.0],
        ],
        [s, -s, 0.0],
    );
    // Normal along (0, 1, -1): y and z tie, y positive.
    tie_case(
        &[
            [0.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [3.0, 2.0, 2.0],
            [0.0, 2.0, 2.0],
        ],
        [0.0, s, -s],
    );
    // Normal along (1, 1, 1): three-way tie.
    let t = 1.0 / 3f64.sqrt();
    tie_case(
        &[[1.0, -1.0, 0.0], [0.0, 1.0, -1.0], [-1.0, 0.0, 1.0]],
        [t, t, t],
    );
    // Normal along (-1, 0, 1) is a tie of x and z: x positive.
    tie_case(
        &[
            [0.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [2.0, 3.0, 2.0],
            [2.0, 0.0, 2.0],
        ],
        [s, 0.0, -s],
    );
}

#[test]
fn origin_of_a_rectangle_is_the_mean_of_its_four_corners() {
    let place = place_tilted(1.0);
    let (a, b) = (3.0, 2.0);
    let corners = [(0.0, 0.0), (a, 0.0), (a, b), (0.0, b)];
    let mut m = [0.0; 3];
    for (u, v) in corners {
        let p = place.pt(u, v);
        m[0] += p.x / 4.0;
        m[1] += p.y / 4.0;
        m[2] += p.z / 4.0;
    }
    let profile = make(rect_ccw(&place, a, b), vec![]);
    let o = profile.frame().origin();
    for (g, e) in [o.x, o.y, o.z].into_iter().zip(m) {
        assert_close(g, e, 1e-13 * 50.0, "origin");
    }
}

// ----------------------------------------------------------- 2. invariance

#[test]
fn cyclic_rotation_of_the_outer_loop_keeps_the_plane_and_the_shapes() {
    for (pn, place) in places(1.0) {
        for name in ["rectangle", "slot", "mixed"] {
            let get = || {
                shapes(&place)
                    .into_iter()
                    .find(|(n, _)| *n == name)
                    .unwrap()
                    .1
            };
            let base = make(get(), vec![]);
            let n = get().len();
            for k in 1..n {
                let mut c = get();
                c.rotate_left(k);
                let rot = make(c, vec![]);
                let (a, b) = (base.frame().z_axis(), rot.frame().z_axis());
                assert!(a.cross(b).length() < 1e-14, "{pn} {name} k={k}");
                assert!(dot(a, b) > 0.0, "{pn} {name} k={k}: same sign");
                assert!(dist(base.frame().origin(), rot.frame().origin()) < 1e-13 * 1e2);
                let (sa, sb) = (signature(&base), signature(&rot));
                assert_eq!(sa.len(), sb.len());
                for (x, y) in sa.iter().zip(&sb) {
                    assert_close(*x, *y, 1e-12 * 10.0, &format!("{pn} {name} k={k}"));
                }
                check_pcurves(&rot, 1e2);
            }
        }
    }
}

#[test]
fn rigid_motion_of_the_input_keeps_the_plane_and_the_shapes() {
    for name in ["rectangle", "slot", "spline loop", "mixed"] {
        let get = |p: &Place| shapes(p).into_iter().find(|(n, _)| *n == name).unwrap().1;
        let xy = place_xy();
        let base = make(get(&xy), vec![]);
        let sb = signature(&base);
        for (pn, place) in places(1.0) {
            let moved = make(get(&place), vec![]);
            // The same plane: the normal is the placement's, by the sign rule.
            let want = canonical(place.normal());
            assert!(
                want.cross(moved.frame().z_axis()).length() < 1e-14,
                "{pn} {name}"
            );
            let sm = signature(&moved);
            assert_eq!(sb.len(), sm.len());
            for (x, y) in sb.iter().zip(&sm) {
                assert_close(*x, *y, 1e-12 * 10.0, &format!("{pn} {name}"));
            }
            check_pcurves(&moved, 1e2);
        }
    }
}

#[test]
fn rigid_motion_with_holes_keeps_the_shapes() {
    let (o, h) = plate(&place_xy(), 1.0, &["circle", "rect", "spline"]);
    let base = signature(&make(o, h));
    for (pn, place) in places(1.0) {
        let (o, h) = plate(&place, 1.0, &["circle", "rect", "spline"]);
        let moved = make(o, h);
        let sm = signature(&moved);
        assert_eq!(base.len(), sm.len(), "{pn}");
        for (x, y) in base.iter().zip(&sm) {
            assert_close(*x, *y, 1e-12 * 10.0, pn);
        }
        check_pcurves(&moved, 1e2);
    }
}

// --------------------------------------------------------- 3. p-curve oracle

#[test]
fn pcurves_pass_the_oracle_for_every_edge_kind_and_every_hole() {
    for (pn, place) in places(1.0) {
        for holes in [
            vec!["circle"],
            vec!["rect"],
            vec!["spline"],
            vec!["circle", "rect", "spline"],
        ] {
            let (o, h) = plate(&place, 1.0, &holes);
            let profile = make(o, h);
            assert_eq!(profile.holes().len(), holes.len(), "{pn}");
            check_pcurves(&profile, 1e2);
        }
        let hole = reverse_loop(&mixed_ccw(&at(&place, 1.0, 1.0), 0.1));
        let profile = make(slot_ccw(&place, 4.0, 1.5), vec![hole]);
        check_pcurves(&profile, 1e2);
    }
}

#[test]
fn spline_pcurve_has_projected_control_points_and_the_same_knots_and_weights() {
    for (pn, place) in places(1.0) {
        // A mixed outer, so a spline of degree 2 is covered, and a cubic hole.
        let profile = make(
            mixed_ccw(&place, 1.0),
            vec![spline_loop(&at(&place, 1.5, 0.5), 0.1, false)],
        );
        let f = profile.frame();
        let mut seen = 0;
        for l in all_loops(&profile) {
            for e in l.edges() {
                if let ProfileEdge::Spline { curve, pcurve } = e {
                    seen += 1;
                    assert_eq!(curve.degree(), pcurve.degree(), "{pn}");
                    assert_eq!(curve.knots().as_slice(), pcurve.knots().as_slice(), "{pn}");
                    assert_eq!(curve.weights(), pcurve.weights(), "{pn}");
                    assert_eq!(curve.control_points().len(), pcurve.control_points().len());
                    for (p, q) in curve.control_points().iter().zip(pcurve.control_points()) {
                        let d = *p - f.origin();
                        assert_close(q.u, dot(d, f.x_axis()), 4e-16 * 1e2, pn);
                        assert_close(q.v, dot(d, f.y_axis()), 4e-16 * 1e2, pn);
                    }
                }
            }
        }
        assert_eq!(seen, 2, "{pn}: the outer's curved spline and the hole");
    }
}

// ----------------------------------------------------------- 4. circle p-curves

#[test]
fn circle_pcurve_has_projected_centre_radius_and_winding_from_the_axis() {
    for (pn, place) in places(1.0) {
        let n = canonical(place.normal());
        // Build the loop counterclockwise about the profile's normal.
        let along = dot(place.normal(), n) > 0.0;
        let (r, l) = (1.5, 4.0);
        let outer = wound(slot_ccw(&place, l, r), along);
        let hole_axis_flip = along; // axis opposite to the placement's z when it is along n
        let hole = vec![full_circle(&place, (1.0, 0.0), 0.5, hole_axis_flip)];
        let profile = make(outer, vec![hole]);
        let f = profile.frame();
        let mut circles = 0;
        for e in profile.outer().edges() {
            if let ProfileEdge::Circle { curve, pcurve } = e {
                circles += 1;
                // The arc's axis is along the profile's normal, so it winds CCW.
                assert!(dot(curve.frame().z_axis(), f.z_axis()) > 0.0, "{pn}");
                assert_eq!(pcurve.winding(), Winding::CounterClockwise, "{pn}");
                let c = curve.frame().origin();
                let d = c - f.origin();
                assert_close(pcurve.centre().u, dot(d, f.x_axis()), 1e-13 * 10.0, pn);
                assert_close(pcurve.centre().v, dot(d, f.y_axis()), 1e-13 * 10.0, pn);
                assert_close(pcurve.start().length(), r, 1e-13 * r, pn);
                let cx = curve.frame().x_axis();
                assert_close(pcurve.start().u, r * dot(cx, f.x_axis()), 1e-13 * r, pn);
                assert_close(pcurve.start().v, r * dot(cx, f.y_axis()), 1e-13 * r, pn);
            }
        }
        assert_eq!(circles, 2, "{pn}");
        // The hole's circle runs clockwise about the normal.
        let he = &profile.holes()[0].edges()[0];
        if let ProfileEdge::Circle { curve, pcurve } = he {
            assert!(dot(curve.frame().z_axis(), f.z_axis()) < 0.0, "{pn}");
            assert_eq!(pcurve.winding(), Winding::Clockwise, "{pn}");
            assert_close(pcurve.start().length(), 0.5, 1e-13, pn);
            let d = place.pt(1.0, 0.0) - f.origin();
            assert_close(pcurve.centre().u, dot(d, f.x_axis()), 1e-13 * 10.0, pn);
            assert_close(pcurve.centre().v, dot(d, f.y_axis()), 1e-13 * 10.0, pn);
        } else {
            panic!("{pn}: hole edge is not a Circle");
        }
        check_pcurves(&profile, 1e2);
    }
}

// ------------------------------------------------------------ 5. types kept

#[test]
fn lines_stay_lines_and_circles_stay_circles() {
    let place = place_tilted(1.0);
    let rect = make(rect_ccw(&place, 3.0, 2.0), vec![]);
    assert_eq!(rect.outer().edges().len(), 4);
    for (i, e) in rect.outer().edges().iter().enumerate() {
        let reference = &rect_ccw(&place, 3.0, 2.0)[i];
        match (e, reference) {
            (ProfileEdge::Line { curve, .. }, ProfileCurve::Line(l)) => assert_eq!(curve, l),
            _ => panic!("edge {i} is not a Line"),
        }
        assert_eq!(rect.outer().sources()[i], i);
    }
    let slot = make(slot_ccw(&place, 4.0, 1.5), vec![]);
    let kinds: Vec<_> = slot
        .outer()
        .edges()
        .iter()
        .map(|e| (is_line(e), is_circle(e), is_spline(e)))
        .collect();
    assert_eq!(
        kinds,
        vec![
            (true, false, false),
            (false, true, false),
            (true, false, false),
            (false, true, false)
        ]
    );
    for (i, e) in slot.outer().edges().iter().enumerate() {
        if let (ProfileEdge::Circle { curve, .. }, ProfileCurve::Circle(c)) =
            (e, &slot_ccw(&place, 4.0, 1.5)[i])
        {
            assert_eq!(curve, c);
        }
    }
}

#[test]
fn a_straight_spline_stays_a_spline() {
    let place = place_tilted(1.0);
    for (degree, pts) in [
        (1usize, vec![(0.0, 0.0), (4.0, 0.0)]),
        (2, vec![(0.0, 0.0), (2.0, 0.0), (4.0, 0.0)]),
        (3, vec![(0.0, 0.0), (1.0, 0.0), (3.0, 0.0), (4.0, 0.0)]),
    ] {
        let curves = vec![
            ProfileCurve::Spline(spline(&place, degree, &[], &pts)),
            line(place.pt(4.0, 0.0), place.pt(4.0, 3.0)),
            line(place.pt(4.0, 3.0), place.pt(0.0, 0.0)),
        ];
        let profile = make(curves, vec![]);
        let e = profile.outer().edges();
        assert_eq!(e.len(), 3, "degree {degree}");
        assert!(
            is_spline(&e[0]) && is_line(&e[1]) && is_line(&e[2]),
            "degree {degree}"
        );
        assert_eq!(profile.outer().sources(), &[0, 1, 2]);
        check_pcurves(&profile, 1e2);
    }
}

// ----------------------------------------------------------------- 6. creases

#[test]
fn closed_square_spline_is_cut_at_its_four_corners() {
    for (pn, place) in places(1.0).into_iter().filter(|(_, p)| along_normal(p)) {
        let profile = make(spline_square(&place, 3.0, true), vec![]);
        let edges = profile.outer().edges();
        assert_eq!(edges.len(), 4, "{pn}");
        assert!(edges.iter().all(is_spline), "{pn}");
        assert_eq!(profile.outer().sources(), &[0, 0, 0, 0], "{pn}");
        let curves: Vec<&NurbsCurve> = edges
            .iter()
            .map(|e| match e {
                ProfileEdge::Spline { curve, .. } => curve,
                _ => unreachable!(),
            })
            .collect();
        for i in 0..4 {
            let end = *curves[i].control_points().last().unwrap();
            let next = curves[(i + 1) % 4].control_points()[0];
            assert_eq!(
                end,
                next,
                "{pn}: piece {i} ends where piece {} starts",
                (i + 1) % 4
            );
        }
        // The corners are the input's control points.
        let input = match &spline_square(&place, 3.0, true)[0] {
            ProfileCurve::Spline(s) => s.clone(),
            _ => unreachable!(),
        };
        assert_eq!(curves.len(), 4, "{pn}");
        for (curve, corner) in curves.iter().zip(&input.control_points()[..4]) {
            assert_eq!(curve.control_points()[0], *corner, "{pn}");
        }
        check_pcurves(&profile, 1e2);
    }
}

#[test]
fn a_spline_circle_has_breaks_but_no_creases_so_it_is_not_cut() {
    let place = place_tilted(1.0);
    let circle = match full_circle(&place, (0.0, 0.0), 2.5, false) {
        ProfileCurve::Circle(c) => c,
        _ => unreachable!(),
    };
    let s = NurbsCurve::from_circle(&circle).unwrap();
    assert!(!s.breaks().is_empty(), "the spline circle does have breaks");
    let profile = make(vec![ProfileCurve::Spline(s)], vec![]);
    assert_eq!(profile.outer().edges().len(), 1);
    assert!(is_spline(&profile.outer().edges()[0]));
    assert_eq!(profile.outer().sources(), &[0]);
    check_pcurves(&profile, 1e2);
}

#[test]
fn crease_angle_above_the_corner_angle_does_not_cut() {
    let place = place_tilted(1.0);
    for angle in [2.0, 3.0, PI] {
        let profile = Profile::new(spline_square(&place, 3.0, true), vec![], angle, tol()).unwrap();
        assert_eq!(profile.outer().edges().len(), 1, "crease angle {angle}");
        assert_eq!(profile.outer().sources(), &[0]);
    }
}

#[test]
fn crease_angle_at_the_corner_angle_cuts_and_just_above_does_not() {
    // In the XY plane with exact corners, the corner angle is exactly pi/2
    // and an angle at least the crease angle is a crease (>=).
    let place = place_xy();
    let at_corner =
        Profile::new(spline_square(&place, 4.0, true), vec![], FRAC_PI_2, tol()).unwrap();
    assert_eq!(at_corner.outer().edges().len(), 4);
    let above = Profile::new(
        spline_square(&place, 4.0, true),
        vec![],
        next_up(FRAC_PI_2),
        tol(),
    )
    .unwrap();
    assert_eq!(above.outer().edges().len(), 1);
}

#[test]
fn creases_in_one_caller_curve_keep_the_sources_of_all_the_curves() {
    for (pn, place) in places(1.0).into_iter().filter(|(_, p)| along_normal(p)) {
        let curves = vec![
            line(place.pt(0.0, 0.0), place.pt(4.0, 0.0)),
            ProfileCurve::Spline(spline(
                &place,
                1,
                &[0.5],
                &[(4.0, 0.0), (4.0, 3.0), (0.0, 3.0)],
            )),
            line(place.pt(0.0, 3.0), place.pt(0.0, 0.0)),
        ];
        let profile = make(curves, vec![]);
        let e = profile.outer().edges();
        assert_eq!(e.len(), 4, "{pn}");
        assert!(
            is_line(&e[0]) && is_spline(&e[1]) && is_spline(&e[2]) && is_line(&e[3]),
            "{pn}"
        );
        assert_eq!(profile.outer().sources(), &[0, 1, 1, 2], "{pn}");
        check_pcurves(&profile, 1e2);
    }
}

// ------------------------------------------------------------------- 7. holes

#[test]
fn a_plate_keeps_zero_one_and_two_holes_in_the_callers_order() {
    let place = place_tilted(1.0);
    let cases: Vec<(Vec<&str>, Vec<usize>)> = vec![
        (vec![], vec![]),
        (vec!["circle"], vec![1]),
        (vec!["rect"], vec![4]),
        (vec!["circle", "rect"], vec![1, 4]),
        (vec!["rect", "circle"], vec![4, 1]),
        (vec!["rect", "spline", "circle"], vec![4, 1, 1]),
    ];
    for (names, counts) in cases {
        let (o, h) = plate(&place, 1.0, &names);
        let profile = make(o, h);
        assert_eq!(profile.outer().edges().len(), 4);
        assert_eq!(profile.outer().sources(), &[0, 1, 2, 3]);
        assert_eq!(profile.holes().len(), names.len());
        for (i, hole) in profile.holes().iter().enumerate() {
            assert_eq!(hole.edges().len(), counts[i], "{names:?} hole {i}");
            let want: Vec<usize> = (0..counts[i]).collect();
            assert_eq!(hole.sources(), &want[..], "{names:?} hole {i}");
            let kind_ok = match names[i] {
                "circle" => is_circle(&hole.edges()[0]),
                "rect" => hole.edges().iter().all(is_line),
                "spline" => is_spline(&hole.edges()[0]),
                _ => unreachable!(),
            };
            assert!(kind_ok, "{names:?} hole {i} has the wrong kind of edges");
        }
        check_pcurves(&profile, 1e2);
    }
}

#[test]
fn hole_circle_against_the_normal_has_a_clockwise_pcurve() {
    // The hole circle's axis is opposite to the placement's z.
    let place = place_tilted(1.0);
    let (o, h) = plate(&place, 1.0, &["circle"]);
    let profile = make(o, h);
    let e = &profile.holes()[0].edges()[0];
    assert_eq!(winding_of(e), Winding::Clockwise);
}

// ---------------------------------------------------------- 8. dynamic range

#[test]
fn sizes_from_a_hundredth_to_a_hundred_thousand_mm_pass_the_oracle() {
    for k in [1e-2, 1e-1, 1.0, 1e1, 1e3, 1e5] {
        for (pn, place) in [("tilted", place_tilted(k)), ("flipped", place_flipped(k))] {
            let (o, h) = plate(&place, k, &["circle", "rect", "spline"]);
            let profile = make(o, h);
            let scale = 6.0 * k + 80.0 * k;
            let want = canonical(place.normal());
            assert!(
                want.cross(profile.frame().z_axis()).length() < 1e-14,
                "{pn} k={k}"
            );
            check_pcurves(&profile, scale);
        }
    }
}

#[test]
fn placed_a_hundred_thousand_mm_from_the_origin_passes_the_oracle() {
    let far = 1e5;
    for k in [1e-2, 1.0, 1e3, 1e5] {
        let place = place([far, -far, far], [2.0, -1.0, 3.0], [1.0, 0.0, 0.0]);
        let (o, h) = plate(&place, k, &["circle", "rect", "spline"]);
        let profile = make(o, h);
        let scale = 6.0 * k + 2.0 * far;
        // Input points are rounded to about 1e-11 mm, which tilts a
        // size-k plane's normal by up to about 1e-11 / k.
        let slack = 1e-14 + 1e-10 / k;
        let want = canonical(place.normal());
        assert!(
            want.cross(profile.frame().z_axis()).length() < slack,
            "k={k}: normal off by {:e}",
            want.cross(profile.frame().z_axis()).length()
        );
        check_pcurves(&profile, scale);
    }
}
