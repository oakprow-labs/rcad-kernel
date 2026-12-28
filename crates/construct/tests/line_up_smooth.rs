//! `line_up_sections` on one smooth closed segment: start at the point of the curve nearest the
//! previous section's start, after moving both sections' centres together (spec 3.6, D7).
//!
//! Oracles: the closed-form parameter of the rational quarter arc, `oracle/circle_params.py`
//! (60-digit decimals; the printed `t*` are the constants below), and, for the ellipse cases
//! (an affine image of the circle keeps the circle's parameter), `oracle/smooth_centred.py`
//! (double precision, bisection on the derivative of the squared distance). Each constant has a
//! comment saying which. The circle is `conic_section` in `common/sections.rs`: knots 0..1, quarter
//! arcs, `t = (k + u)/4`.
//!
//! The target is `T = a0 + (cB - cA)`: only the offset of the previous start from its own centre
//! matters, so a section moved bodily (the oblique cylinder) is not moved along its curve. For a
//! circle of radius `r` about `c`, `T - cB = a0 - cA`, so the nearest point of a circle to a
//! circle's start is always the point at the start's own angle.
//!
//! The exact edges (move threshold, ambiguity clauses, closing angle) are in
//! `line_up_smooth_boundaries.rs`.

use crate::common::sections::*;
use nurbs::{NurbsCurve, NurbsError};
use rcad_construct::{
    ConstructError, LineUpOptions, LoftOptions, SectionChange, StartMove, line_up_sections, loft,
};

fn t() -> numeric::Tolerance {
    tol(1e-5, 1e-11)
}

fn run(sections: &[Section]) -> Result<rcad_construct::LinedUp, ConstructError> {
    line_up_sections(sections, LineUpOptions::default(), t())
}

#[track_caller]
fn parameter(change: SectionChange) -> f64 {
    match change.start {
        StartMove::Parameter(p) => p,
        other => panic!("expected a Parameter move, got {other:?}"),
    }
}

fn only(section: &Section) -> &NurbsCurve {
    assert_eq!(section.len(), 1);
    &section[0]
}

#[track_caller]
fn assert_starts_at(section: &Section, expected: Xyz, error: f64) {
    let s = start_of(only(section));
    for i in 0..3 {
        assert!(
            (s[i] - expected[i]).abs() <= error,
            "start {s:?} is not {expected:?} within {error:e}"
        );
    }
}

// ---------------------------------------------------------------- the circle, rotated

/// oracle/circle_params.py: (theta in degrees, t*). Section 1 is section 0's circle turned by
/// theta, so the point of it nearest section 0's start (1, 0) is at the angle -theta.
const STARTS: [(f64, f64); 3] = [
    (30.0, 0.9147296556494727),  // angle 330, quarter 3, u 0.6589186225978911
    (100.0, 0.7201498265389317), // angle 260, quarter 2, u 0.8805993061557266
    (250.0, 0.3080977173427108), // angle 110, quarter 1, u 0.23239086937084327
];

#[test]
fn a_circle_turned_is_started_at_the_nearest_point() {
    for (deg, expected) in STARTS {
        let sections = vec![
            circle_section(1.0, 0.0, 0.0),
            circle_section(1.0, f64::to_radians(deg), 1.0),
        ];
        let out = run(&sections).unwrap();
        let got = parameter(out.changes[1]);
        assert!(
            (got - expected).abs() < 1e-9,
            "theta = {deg}: {got} vs {expected}"
        );
        assert!(!out.changes[1].turned);
        // B(t*) is above section 0's start, to 1e-12 (oracle 3).
        assert_starts_at(&out.sections[1], [1.0, 0.0, 1.0], 1e-12);
        // The domain is the one given.
        let d = only(&out.sections[1]).domain();
        assert_eq!((d.start(), d.end()), (0.0, 1.0));
        // The given curve evaluated at t* is that point too.
        let b = only(&sections[1]).point_at(got).unwrap();
        assert!(
            (b.x - 1.0).abs() < 1e-12 && b.y.abs() < 1e-12 && (b.z - 1.0).abs() < 1e-12,
            "theta = {deg}: {b:?}"
        );
    }
}

/// Turned by whole quarters, the nearest point is where two of the circle's arcs meet. It is
/// found by Newton's method, to within rounding, which grows with the distance from the origin.
/// The start is that knot exactly: a span as short as the rounding is refused by `loft` as
/// `KnotAtEnd`.
#[test]
fn a_circle_turned_by_whole_quarters_starts_at_its_own_knot() {
    for quarters in 1..4 {
        let turn = f64::from(quarters) * std::f64::consts::FRAC_PI_2;
        for (off, turn) in [
            ([0.0; 3], turn - 1e-9),
            ([0.0; 3], turn),
            ([0.0; 3], turn + 1e-9),
            ([1e3, 2e3, 5e2], turn),
            ([1e6, -7e5, 3e5], turn),
        ] {
            let sections = [
                circle_section(3.0, 0.0, 0.0),
                circle_section(1.0, turn, 1.0),
            ];
            let sections = sections.map(|section| translate(&section, off));
            let out = run(&sections).unwrap();
            assert_eq!(
                parameter(out.changes[1]),
                1.0 - 0.25 * f64::from(quarters),
                "{off:?} {turn}"
            );
            let knots = |section: &Section| only(section).knots().as_slice().len();
            assert_eq!(knots(&out.sections[1]), knots(&sections[1]));
            loft(&out.sections, LoftOptions::default(), t()).unwrap();
        }
    }
}

#[test]
fn the_first_section_is_left_alone() {
    let sections = vec![circle_section(1.0, 0.0, 0.0), circle_section(1.0, 1.0, 1.0)];
    let out = run(&sections).unwrap();
    assert_eq!(out.sections[0], sections[0]);
    assert_eq!(
        out.changes[0],
        SectionChange::new(false, StartMove::Unchanged)
    );
}

#[test]
fn the_curve_is_the_same_curve_started_elsewhere() {
    let given = circle_section(1.0, f64::to_radians(100.0), 1.0);
    let out = run(&[circle_section(1.0, 0.0, 0.0), given.clone()]).unwrap();
    let (old, new) = (only(&given), only(&out.sections[1]));
    // with_start maps a parameter u of the old curve to u - start (u >= start) or u + 1 - start.
    let start = parameter(out.changes[1]);
    for u in [0.0, 0.1, 0.5, 0.9, 1.0] {
        let u_new = if u >= start {
            u - start
        } else {
            u + 1.0 - start
        };
        let (a, b) = (old.point_at(u).unwrap(), new.point_at(u_new).unwrap());
        assert!(
            (a.x - b.x).abs() < 1e-11 && (a.y - b.y).abs() < 1e-11 && (a.z - b.z).abs() < 1e-11,
            "u = {u}"
        );
    }
}

#[test]
fn a_larger_circle_in_section_zero_gives_the_same_parameter() {
    // Section 0's start (3, 0, 0) is 3 from its centre along +x; the target is 3 along +x from
    // section 1's centre, whose nearest point on the unit circle is at angle 0, as before.
    for (deg, expected) in STARTS {
        let sections = vec![
            circle_section(3.0, 0.0, 0.0),
            circle_section(1.0, f64::to_radians(deg), 1.0),
        ];
        let got = parameter(run(&sections).unwrap().changes[1]);
        assert!(
            (got - expected).abs() < 1e-9,
            "theta = {deg}: {got} vs {expected}"
        );
    }
}

#[test]
fn a_section_already_started_at_the_nearest_point_is_unchanged_bit_for_bit() {
    let sections = vec![circle_section(1.0, 0.0, 0.0), circle_section(1.0, 0.0, 1.0)];
    let out = run(&sections).unwrap();
    assert_eq!(
        out.changes[1],
        SectionChange::new(false, StartMove::Unchanged)
    );
    assert_eq!(out.sections[1], sections[1]);
}

// ---------------------------------------------------------------- the centring (oracle 4)

#[test]
fn an_oblique_cylinder_is_not_moved() {
    // The same circle, centred at (5, 0, 1). Its nearest point to the raw start (1, 0, 0) is the
    // point at angle 180 degrees, (4, 0, 1): a raw nearest point would move the start half a turn.
    // After moving both centres together, the target is (6, 0, 1), which is the start.
    let b = conic_section([5.0, 0.0, 1.0], 1.0, 1.0, 0.0);
    let sections = vec![circle_section(1.0, 0.0, 0.0), b];
    let out = run(&sections).unwrap();
    assert_eq!(
        out.changes[1],
        SectionChange::new(false, StartMove::Unchanged)
    );
    assert_eq!(out.sections[1], sections[1], "bit for bit");
}

#[test]
fn an_oblique_circle_turned_is_started_where_the_straight_one_is() {
    // The oblique centre changes nothing about where on the curve the start goes: the same
    // parameters as the straight cylinder (`STARTS`).
    for (deg, expected) in STARTS {
        let b = conic_section([5.0, 0.0, 1.0], 1.0, 1.0, f64::to_radians(deg));
        let out = run(&[circle_section(1.0, 0.0, 0.0), b]).unwrap();
        let got = parameter(out.changes[1]);
        assert!(
            (got - expected).abs() < 1e-9,
            "theta = {deg}: {got} vs {expected}"
        );
        assert_starts_at(&out.sections[1], [6.0, 0.0, 1.0], 1e-12);
    }
}

#[test]
fn moving_section_zero_bodily_changes_nothing() {
    // Only a0 - cA counts: section 0 slid by an integer vector gives the same answers.
    for (deg, expected) in STARTS {
        let a = conic_section([-3.0, 2.0, 7.0], 1.0, 1.0, 0.0);
        let out = run(&[a, circle_section(1.0, f64::to_radians(deg), 1.0)]).unwrap();
        let got = parameter(out.changes[1]);
        assert!(
            (got - expected).abs() < 1e-9,
            "theta = {deg}: {got} vs {expected}"
        );
    }
}

// ---------------------------------------------------------------- how far a move must be

#[test]
fn a_move_far_under_and_far_over_the_tolerance() {
    // A rotation whose nearest point is a chord `2 sin(theta/2)` from the given start: moved if
    // that is `>= linear`. The factors are 1e-3 and 1e3 of the tolerance; the exact edge is in
    // `line_up_smooth_boundaries.rs`.
    let linear: f64 = 1e-3;
    for (factor, moved) in [(1e-3, false), (1e3, true)] {
        let theta = 2.0 * (linear * factor / 2.0).asin();
        let sections = vec![
            circle_section(1.0, 0.0, 0.0),
            circle_section(1.0, theta, 1.0),
        ];
        let out =
            line_up_sections(&sections, LineUpOptions::default(), tol(linear, 1e-11)).unwrap();
        assert_eq!(
            matches!(out.changes[1].start, StartMove::Parameter(_)),
            moved,
            "factor {factor}"
        );
        if !moved {
            assert_eq!(out.sections[1], sections[1], "copied bit for bit");
        }
    }
}

// ---------------------------------------------------------------- turning and moving together

#[test]
fn a_mirrored_circle_is_turned_and_started_at_the_nearest_point() {
    let given = mirror_x(&circle_section(1.0, f64::to_radians(30.0), 1.0));
    let out = run(&[circle_section(1.0, 0.0, 0.0), given.clone()]).unwrap();
    assert!(out.changes[1].turned);
    assert_starts_at(&out.sections[1], [1.0, 0.0, 1.0], 1e-12);
    // The parameter is read on the turned curve: moving the turned curve (the segment reversed)
    // to that parameter gives the returned section.
    let turned = only(&given).reversed().unwrap();
    let start = parameter(out.changes[1]);
    let moved = turned.with_start(start, t()).unwrap();
    assert_eq!(only(&out.sections[1]), &moved);
}

// ---------------------------------------------------------------- a section that is not smooth

#[test]
fn a_closed_segment_with_a_corner_at_its_start_is_not_moved() {
    // One degree-1 segment through the corners of a square and back: its start and end tangents
    // differ by a right angle, which is at least the angular tolerance, so `with_start` calls it
    // a crease (D8) and the given start stays, although the nearest point, (1, 0, 1), is 1 away.
    let corners = [
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    let knots = nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let square = NurbsCurve::new(
        knots,
        corners.iter().map(|&q| pt(q)).collect(),
        vec![1.0; 5],
    )
    .unwrap();
    assert!(
        matches!(square.with_start(3.5, t()), Err(NurbsError::Crease { .. })),
        "fixture"
    );
    let sections = vec![circle_section(1.0, 0.0, 0.0), vec![square]];
    let out = run(&sections).unwrap();
    assert_eq!(
        out.changes[1],
        SectionChange::new(false, StartMove::Unchanged)
    );
    assert_eq!(out.sections[1], sections[1]);
}

// ---------------------------------------------------------------- ambiguity (oracle 7)

/// Section 0: a circle of radius 0.1 about the origin, started at angle `theta` (so at
/// `0.1 (cos theta, sin theta, 0)`). Section 1: the ellipse with semi-axes 2 (x) and 0.5 (y)
/// about (0, 0, 1). The target relative to the ellipse's centre is the start's offset from its
/// own centre, `(0.1 cos theta, 0.1 sin theta)`; the lift only moves both together.
fn small_circle_and_ellipse(theta: f64) -> Vec<Section> {
    vec![
        conic_section([0.0, 0.0, 0.0], 0.1, 0.1, theta),
        conic_section([0.0, 0.0, 1.0], 2.0, 0.5, 0.0),
    ]
}

#[test]
fn a_target_on_the_axis_of_an_ellipse_has_two_nearest_points() {
    // oracle/smooth_centred.py: for the offset (0.1, 0) the squared distance to the ellipse
    // (2 cos p, 0.5 sin p) has derivative sin p (4 * 0.1 - 7.5 cos p), so the minima are at
    // cos p = 4/75: p = 1.5174376770925875 and 2 pi - p, parameters 0.24066834364403483 and
    // 0.7593316563559651, both 0.4993328882953068 away, and about 1.0 apart. Mirror images.
    let sections = small_circle_and_ellipse(0.0);
    let err = run(&sections).unwrap_err();
    match err {
        ConstructError::AmbiguousStart {
            section: 1,
            first,
            second,
            difference,
        } => {
            let mut p = [first, second];
            p.sort_by(|a, b| a.partial_cmp(b).unwrap());
            assert!((p[0] - 0.24066834364403483).abs() < 1e-8, "{p:?}");
            assert!((p[1] - 0.7593316563559651).abs() < 1e-8, "{p:?}");
            assert!(
                difference < 1e-12,
                "mirror images are equally near, got {difference:e}"
            );
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn as_given_does_not_look_for_a_start() {
    let sections = small_circle_and_ellipse(0.0);
    let out =
        line_up_sections(&sections, LineUpOptions::default().with_as_given(true), t()).unwrap();
    assert_eq!(out.sections, sections);
    assert_eq!(
        out.changes,
        vec![SectionChange::new(false, StartMove::Unchanged); 2]
    );
}

#[test]
fn two_nearly_equal_nearest_points_are_ambiguous() {
    // The start sits `delta = 0.1 * linear` off the axis, so the feet differ in distance by about
    // 2 delta = 0.2 linear (oracle/smooth_centred.py: 1.999821738818408e-06 for delta = 1e-6),
    // under the tolerance, and the points are 1 apart: refused.
    let linear: f64 = 1e-5;
    let delta = 0.1 * linear;
    let theta = (delta / 0.1).asin();
    match run(&small_circle_and_ellipse(theta)).unwrap_err() {
        ConstructError::AmbiguousStart {
            section: 1,
            first,
            second,
            difference,
        } => {
            let mut p = [first, second];
            p.sort_by(|a, b| a.partial_cmp(b).unwrap());
            assert!((p[0] - 0.2406683448786254).abs() < 1e-8, "{p:?}");
            assert!((p[1] - 0.7593316575896317).abs() < 1e-8, "{p:?}");
            assert!(
                (difference - 1.999821738818408e-06).abs() < 1e-10,
                "{difference:e}"
            );
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn two_clearly_different_nearest_points_choose_the_nearer() {
    // delta = 10 * linear: the feet differ by about 20 linear (oracle/smooth_centred.py:
    // 0.00019998217391148376 for delta = 1e-4). The nearer, on the side of the start's offset
    // (y > 0), is at parameter 0.2406684716765871.
    let linear: f64 = 1e-5;
    let delta = 10.0 * linear;
    let theta = (delta / 0.1).asin();
    let out = run(&small_circle_and_ellipse(theta)).unwrap();
    let got = parameter(out.changes[1]);
    assert!((got - 0.2406684716765871).abs() < 1e-8, "{got}");
    let s = start_of(only(&out.sections[1]));
    assert!((s[2] - 1.0).abs() < 1e-12, "{s:?}");
    assert!(s[1] > 0.4, "the nearer foot is on the side y > 0: {s:?}");
}

#[test]
fn a_circle_against_a_circle_is_never_ambiguous() {
    // The target is at the offset of the start from the centre, on the circle: one nearest point.
    let a = conic_section([-1.0, 0.0, 0.0], 1.0, 1.0, 0.0);
    let b = conic_section([0.5, 0.0, 1.0], 1.0, 1.0, 0.0);
    let sections = vec![a, b];
    let out = run(&sections).unwrap();
    assert_eq!(out.changes[1].start, StartMove::Unchanged);
    assert_eq!(out.sections[1], sections[1]);
}

// ---------------------------------------------------------------- chains and other sections

#[test]
fn each_circle_is_started_at_the_previous_circles_start() {
    let sections = vec![
        circle_section(1.0, 0.0, 0.0),
        circle_section(1.0, f64::to_radians(100.0), 1.0),
        circle_section(1.0, f64::to_radians(250.0), 2.0),
    ];
    let out = run(&sections).unwrap();
    for (i, section) in out.sections.iter().enumerate().take(3).skip(1) {
        assert_starts_at(section, [1.0, 0.0, i as f64], 1e-12);
    }
}

#[test]
fn lining_up_again_changes_nothing() {
    let sections = vec![
        circle_section(1.0, 0.0, 0.0),
        circle_section(1.0, f64::to_radians(250.0), 1.0),
    ];
    let once = run(&sections).unwrap();
    let twice = run(&once.sections).unwrap();
    assert_eq!(twice.sections, once.sections, "bit for bit");
    assert_eq!(
        twice.changes,
        vec![SectionChange::new(false, StartMove::Unchanged); 2]
    );
}

#[test]
fn a_one_segment_circle_against_a_four_segment_square_is_refused() {
    assert!(matches!(
        run(&[circle_section(1.0, 0.0, 0.0), unit_square(1.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 1,
            expected: 1,
            found: 4
        }
    ));
}

#[test]
fn the_input_is_not_modified() {
    let sections = vec![circle_section(1.0, 0.0, 0.0), circle_section(1.0, 2.0, 1.0)];
    let before = sections.clone();
    let _ = run(&sections);
    assert_eq!(sections, before);
}

// ---------------------------------------------------------------- errors from P4-2 pass through unchanged

/// Section 0: a unit square about the origin at z = 0, started at the middle of its top side,
/// `(0, 0.5, 0)`: its start is `(0, 0.5)` from its centre. Section 1 (z = 1) is the given curve,
/// whose arc-length centre is about `(0, 0.5, 1)`, so the target is about `(0, 1, 1)`: the middle
/// of the curve's top leg, `(1, 1) -> (-1, 1)`, 1 from the curve's start `(0, 0, 1)`. So the
/// start must move, and `with_start` is called. The curves are listed with the same outline:
/// `(0, 0)` along +x to `(1, 0)`, up to `(1, 1)`, left to `(-1, 1)`, down to `(-1, 0)`, and
/// back along +x to `(0, 0)`; its closing joint is smooth (both tangents +x).
fn moving_pair(points: &[Xyz], knots: Vec<f64>, weights: Vec<f64>) -> Vec<Section> {
    vec![
        polyline_segment(&[
            [0.0, 0.5, 0.0],
            [-0.5, 0.5, 0.0],
            [-0.5, -0.5, 0.0],
            [0.5, -0.5, 0.0],
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.0],
        ]),
        polyline_segment_with(points, knots, weights),
    ]
}

/// The outline above, with two extra points on the first leg: `(0.001, 0)` and a point 2^-30
/// further along, then the corners.
fn outline(extra_end: bool) -> Vec<Xyz> {
    let mut p = vec![
        [0.0, 0.0, 1.0],
        [0.001, 0.0, 1.0],
        [0.001 + pow2(-30), 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
        [-1.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
    ];
    if extra_end {
        p.push([0.0, 0.0, 1.0]);
    }
    p
}

#[test]
fn knots_that_collide_when_the_start_moves_are_reported_as_with_start_reports_them() {
    // Knots 1e-3 and next_up(1e-3) lie below the new start (parameter 0.6, the middle of the top
    // leg, which is the span [0.5, 0.7]) and are moved by `u + (1 - 0.6)`: both round to the same
    // f64 (oracle/smooth_centred.py: no start within 2e-9 of 0.6 separates them).
    let knots = vec![0.0, 0.0, 1e-3, up(1e-3), 0.3, 0.5, 0.7, 0.9, 1.0, 1.0];
    let sections = moving_pair(&outline(false), knots, vec![1.0; 8]);
    for i in -3..=3 {
        let start = 0.6 + i as f64 * 1e-9;
        assert!(
            matches!(
                only(&sections[1]).with_start(start, t()),
                Err(NurbsError::KnotsCollide { .. })
            ),
            "fixture: start {start}"
        );
    }
    let err = run(&sections).unwrap_err();
    assert!(
        matches!(err, ConstructError::Nurbs(NurbsError::KnotsCollide { .. })),
        "{err:?}"
    );
}

#[test]
fn weights_too_far_apart_for_the_moved_start_are_reported_unchanged() {
    // First weight 1e-150, the rest 1e150: moving the start joins the first piece to the end with
    // a factor of 1e300, and 1e150 * 1e300 overflows. The start is in the middle of the top leg,
    // parameter 4.5, wherever in it. oracle/edges.py.
    let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 7.0];
    let mut weights = vec![1e150; 8];
    weights[0] = 1e-150;
    let sections = moving_pair(&outline(false), knots, weights);
    assert_eq!(
        only(&sections[1]).with_start(4.5, t()).unwrap_err(),
        NurbsError::WeightsTooFarApart,
        "fixture"
    );
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::Nurbs(NurbsError::WeightsTooFarApart)
    );
}

#[test]
fn a_zero_tangent_at_the_closing_joint_is_reported_not_taken_for_a_crease() {
    // The last control point is repeated: the derivative at the end is zero, so the closing
    // joint has no angle. That is `Nurbs(UndefinedTangent)` (spec 2), not a crease (which would
    // leave the start Unchanged).
    let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.0];
    let sections = moving_pair(&outline(true), knots, vec![1.0; 9]);
    assert!(
        matches!(
            only(&sections[1]).with_start(4.5, t()),
            Err(NurbsError::UndefinedTangent { .. })
        ),
        "fixture"
    );
    let err = run(&sections).unwrap_err();
    assert!(
        matches!(
            err,
            ConstructError::Nurbs(NurbsError::UndefinedTangent { .. })
        ),
        "{err:?}"
    );
}

// ---------------------------------------------------------------- Pass 2: orientation before start

#[test]
fn ambiguous_start_is_reached_when_the_orientations_agree() {
    // The control for the next test: the ellipse against the small circle, both in xy.
    let err = run(&small_circle_and_ellipse(0.0)).unwrap_err();
    assert!(
        matches!(err, ConstructError::AmbiguousStart { section: 1, .. }),
        "{err:?}"
    );
}

#[test]
fn orientation_is_checked_before_the_start_on_the_same_section() {
    // The same ellipse against the small circle lying in the xz plane (its start offset (0.1, 0,
    // 0) from its centre is the same, so the start would be ambiguous too): the vector areas are
    // at right angles, which is reported first.
    let a = map_points(&conic_section([0.0, 0.0, 0.0], 0.1, 0.1, 0.0), |q| {
        [q[0], 0.0, q[1]]
    });
    let b = conic_section([0.0, 0.0, 1.0], 2.0, 0.5, 0.0);
    let err = run(&[a, b]).unwrap_err();
    assert!(
        matches!(
            err,
            ConstructError::OrientationsAtRightAngles { section: 1, .. }
        ),
        "{err:?}"
    );
}
