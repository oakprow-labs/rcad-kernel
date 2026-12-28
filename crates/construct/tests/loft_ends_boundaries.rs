//! P4-15 part a: the thresholds and the order of refusals of `loft_with_ends`.
//!
//! Each threshold is tested exactly at it, just under and just over, with the
//! `<` or `<=` the spec states:
//!
//! - a given first-derivative vector is refused when its length is `<`
//!   `tolerance.linear()`; exactly at it passes (`next_down` refused, `next_up`
//!   passes); `0` and `-0.0` are refused; second derivatives may be zero;
//! - the vectors at a joint (and a closed section's seam) must be strictly
//!   closer than `linear`: `<` passes, `linear` itself is refused;
//! - `degree <= n + s + e - 1` passes, one more is `InvalidDegree`;
//!   `s <= degree - 1` passes, `s = degree` is `TooManyEndDerivatives`;
//! - the fewest sections with a chosen degree `d` is `max(2, d + 1 - s - e)`;
//!   one fewer is `InvalidDegree`, or `TooFewSections` below two.
//!
//! The order of errors is the spec's list for `loft_with_ends`.
//!
//! Written before the implementation; public API only; names provisional.

use crate::common;
use crate::ends_common;

use common::*;
use ends_common::*;
use geometry::Vector3;
use nurbs::NurbsCurve;
use rcad_construct::{ConstructError, EndDerivatives, LoftEnd, LoftEnds, LoftOptions};

fn lines(n: usize) -> Vec<Vec<NurbsCurve>> {
    (0..n).map(line_section).collect()
}

fn bends(n: usize) -> Vec<Vec<NurbsCurve>> {
    (0..n).map(bend_section).collect()
}

fn triangles(n: usize) -> Vec<Vec<NurbsCurve>> {
    (0..n).map(triangle_section).collect()
}

fn up() -> Vector3 {
    v(0.0, 0.0, 1.0)
}

/// `segments` rows of `count` copies of `t`.
fn constant(segments: usize, count: usize, t: Vector3) -> Vec<Vec<Vector3>> {
    vec![vec![t; count]; segments]
}

fn tangent_only(rows: Vec<Vec<Vector3>>) -> EndDerivatives {
    derivatives(rows, None)
}

fn first_end(end: EndDerivatives) -> LoftEnds {
    loft_ends(Some(end), None)
}

fn last_end(end: EndDerivatives) -> LoftEnds {
    loft_ends(None, Some(end))
}

fn run(
    sections: &[Vec<NurbsCurve>],
    ends: &LoftEnds,
    degree: Option<usize>,
) -> Result<rcad_construct::Loft, ConstructError> {
    ends_loft(
        sections,
        ends,
        match degree {
            Some(degree) => LoftOptions::default().with_degree(degree),
            None => LoftOptions::default(),
        },
        tolerance(),
    )
}

fn linear() -> f64 {
    tolerance().linear()
}

// ---- zero tangent: refused when length < linear ----

/// A vector of length exactly `x` along the axis `axis` (0, 1, 2), sign `sign`.
fn along(axis: usize, x: f64, sign: f64) -> Vector3 {
    let mut c = [0.0; 3];
    c[axis] = sign * x;
    v(c[0], c[1], c[2])
}

#[test]
fn a_tangent_exactly_at_the_linear_tolerance_passes() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let mut rows = constant(1, 2, up());
            rows[0][1] = along(axis, linear(), sign);
            let l = run(&lines(2), &first_end(tangent_only(rows)), None);
            assert!(l.is_ok(), "axis {axis}, sign {sign}: {:?}", l.err());
        }
    }
}

#[test]
fn a_tangent_just_under_the_linear_tolerance_is_refused() {
    let under = next_down(linear());
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let mut rows = constant(1, 2, up());
            rows[0][1] = along(axis, under, sign);
            match run(&lines(2), &first_end(tangent_only(rows)), None) {
                Err(ConstructError::ZeroTangent {
                    end: LoftEnd::First,
                    segment: 0,
                    index: 1,
                    length,
                }) => assert_eq!(length.to_bits(), under.to_bits(), "axis {axis}"),
                other => panic!("axis {axis}, sign {sign}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_tangent_just_over_the_linear_tolerance_passes() {
    let over = next_up(linear());
    for axis in 0..3 {
        let mut rows = constant(1, 2, up());
        rows[0][0] = along(axis, over, 1.0);
        let l = run(&lines(2), &last_end(tangent_only(rows)), None);
        assert!(l.is_ok(), "axis {axis}: {:?}", l.err());
    }
}

#[test]
fn zero_and_negative_zero_tangents_are_refused() {
    for zero in [v(0.0, 0.0, 0.0), v(-0.0, -0.0, -0.0), v(0.0, -0.0, 0.0)] {
        let mut rows = constant(1, 2, up());
        rows[0][0] = zero;
        match run(&lines(2), &last_end(tangent_only(rows)), None) {
            Err(ConstructError::ZeroTangent {
                end: LoftEnd::Last,
                segment: 0,
                index: 0,
                length,
            }) => assert_eq!(length, 0.0),
            other => panic!("{zero:?}: {other:?}"),
        }
    }
}

#[test]
fn the_zero_tangent_names_the_end_segment_and_index() {
    // A zero at a joint is in both segments' vectors; the first segment is named.
    for (segment, index) in [(0, 0), (0, 1), (1, 1)] {
        for end in [LoftEnd::First, LoftEnd::Last] {
            let mut rows = constant(2, 2, up());
            rows[segment][index] = Vector3::ZERO;
            rows[1][0] = rows[0][1];
            let given = tangent_only(rows);
            let ends = if end == LoftEnd::First {
                first_end(given)
            } else {
                last_end(given)
            };
            match run(&bends(2), &ends, None) {
                Err(ConstructError::ZeroTangent {
                    end: e,
                    segment: s,
                    index: i,
                    ..
                }) => assert_eq!((e, s, i), (end, segment, index)),
                other => panic!("{end:?} ({segment}, {index}): {other:?}"),
            }
        }
    }
}

#[test]
fn a_zero_second_derivative_is_accepted() {
    let end = derivatives(constant(1, 2, up()), Some(constant(1, 2, Vector3::ZERO)));
    for ends in [first_end(end.clone()), last_end(end)] {
        assert!(run(&lines(2), &ends, None).is_ok());
    }
}

// ---- the joints of the field: refused when gap >= linear ----

/// Two segments, one vector per control point, all `(0, 0, 1)` except the first
/// of segment 1, which is `(g, 0, 1)`: the gap at joint 0 is exactly `g`.
fn joint_gap_rows(g: f64) -> Vec<Vec<Vector3>> {
    let mut rows = constant(2, 2, up());
    rows[1][0] = v(g, 0.0, 1.0);
    rows
}

#[test]
fn a_joint_gap_under_the_tolerance_passes_and_at_it_is_refused() {
    let lin = linear();
    assert!(
        run(
            &bends(2),
            &first_end(tangent_only(joint_gap_rows(next_down(lin)))),
            None
        )
        .is_ok()
    );
    assert!(
        run(
            &bends(2),
            &first_end(tangent_only(joint_gap_rows(0.0))),
            None
        )
        .is_ok()
    );
    for g in [lin, next_up(lin)] {
        match run(&bends(2), &first_end(tangent_only(joint_gap_rows(g))), None) {
            Err(ConstructError::EndDerivativeNotJoined {
                end: LoftEnd::First,
                order: 1,
                joint: 0,
                gap,
            }) => assert_eq!(gap.to_bits(), g.to_bits()),
            other => panic!("gap {g:e}: {other:?}"),
        }
    }
}

#[test]
fn the_joint_check_applies_to_the_last_end_and_to_the_second_derivative() {
    let lin = linear();
    let good = derivatives(constant(2, 2, up()), Some(joint_gap_rows(next_down(lin))));
    assert!(run(&bends(2), &last_end(good), None).is_ok());
    let bad = derivatives(constant(2, 2, up()), Some(joint_gap_rows(lin)));
    match run(&bends(2), &last_end(bad), None) {
        Err(ConstructError::EndDerivativeNotJoined {
            end: LoftEnd::Last,
            order: 2,
            joint: 0,
            ..
        }) => {}
        other => panic!("{other:?}"),
    }
}

/// Three segments, closed: joints 0 and 1, and the seam is joint 2 (`segments - 1`).
fn closed_rows(joint1: f64, seam: f64) -> Vec<Vec<Vector3>> {
    let mut rows = constant(3, 2, up());
    rows[2][0] = v(joint1, 0.0, 1.0); // joint 1: rows[1][1] is (0, 0, 1)
    rows[2][1] = v(seam, 0.0, 1.0); // seam: rows[0][0] is (0, 0, 1)
    // joint 1 compares rows[1][1] with rows[2][0].
    rows
}

#[test]
fn the_seam_of_a_closed_section_is_checked_after_the_joints() {
    let lin = linear();
    assert!(
        run(
            &triangles(2),
            &first_end(tangent_only(closed_rows(0.0, next_down(lin)))),
            None
        )
        .is_ok()
    );
    match run(
        &triangles(2),
        &first_end(tangent_only(closed_rows(0.0, lin))),
        None,
    ) {
        Err(ConstructError::EndDerivativeNotJoined {
            end: LoftEnd::First,
            order: 1,
            joint: 2,
            ..
        }) => {}
        other => panic!("seam: {other:?}"),
    }
    // Joint 1 and the seam both off: the joint comes first.
    match run(
        &triangles(2),
        &first_end(tangent_only(closed_rows(lin, lin))),
        None,
    ) {
        Err(ConstructError::EndDerivativeNotJoined { joint: 1, .. }) => {}
        other => panic!("joint 1 before the seam: {other:?}"),
    }
}

#[test]
fn an_open_section_has_no_seam_check() {
    // The first and last vectors of an open section may differ.
    let mut rows = constant(2, 2, up());
    rows[0][0] = v(5.0, 0.0, 1.0);
    assert!(run(&bends(2), &first_end(tangent_only(rows)), None).is_ok());
}

/// Two segments, `(1, 0, 0)` everywhere except the first vector of segment 1,
/// which is `(1, 0, g)`: the gap at joint 0 is exactly `g`, along `z` only.
fn z_joint_rows(g: f64) -> Vec<Vec<Vector3>> {
    let mut rows = constant(2, 2, v(1.0, 0.0, 0.0));
    rows[1][0] = v(1.0, 0.0, g);
    rows
}

#[test]
fn a_joint_gap_along_z_alone_is_measured() {
    let lin = linear();
    assert!(
        run(
            &bends(2),
            &first_end(tangent_only(z_joint_rows(next_down(lin)))),
            None
        )
        .is_ok()
    );
    for g in [lin, next_up(lin)] {
        match run(&bends(2), &first_end(tangent_only(z_joint_rows(g))), None) {
            Err(ConstructError::EndDerivativeNotJoined {
                end: LoftEnd::First,
                order: 1,
                joint: 0,
                gap,
            }) => assert_eq!(gap.to_bits(), g.to_bits()),
            other => panic!("z gap {g:e}: {other:?}"),
        }
    }
}

#[test]
fn a_seam_gap_along_z_alone_is_measured() {
    let lin = linear();
    let seam = |g: f64| {
        let mut rows = constant(3, 2, v(1.0, 0.0, 0.0));
        rows[2][1] = v(1.0, 0.0, g);
        rows
    };
    assert!(
        run(
            &triangles(2),
            &first_end(tangent_only(seam(next_down(lin)))),
            None
        )
        .is_ok()
    );
    match run(&triangles(2), &first_end(tangent_only(seam(lin))), None) {
        Err(ConstructError::EndDerivativeNotJoined {
            end: LoftEnd::First,
            order: 1,
            joint: 2,
            gap,
        }) => assert_eq!(gap.to_bits(), lin.to_bits()),
        other => panic!("z seam: {other:?}"),
    }
}

/// Three segments at height `k` around a triangle whose last point is
/// `(gap, 0, k)` and first `(0, 0, k)`: the section's own seam gap is
/// exactly `gap`, so it is closed when `gap < linear` and open otherwise.
fn nearly_closed_section(k: usize, gap: f64) -> Vec<NurbsCurve> {
    let h = k as f64;
    let (a, b, c) = (p(0.0, 0.0, h), p(4.0, 0.0, h), p(1.0, 3.0, h));
    vec![
        line_curve(a, b, 0.0, 1.0),
        line_curve(b, c, 0.0, 2.0),
        line_curve(c, p(gap, 0.0, h), 5.0, 6.0),
    ]
}

#[test]
fn the_seam_is_checked_only_when_the_sections_seam_gap_is_under_the_tolerance() {
    let lin = linear();
    // The vectors' own seam is 5 apart; their joints are exact.
    let mut rows = constant(3, 2, up());
    rows[2][1] = v(5.0, 0.0, 1.0);
    let ends = first_end(tangent_only(rows));
    // Exactly at the tolerance and just over: open sections, no seam check.
    for gap in [lin, next_up(lin)] {
        let sections: Vec<_> = (0..2).map(|k| nearly_closed_section(k, gap)).collect();
        assert!(
            run(&sections, &ends, None).is_ok(),
            "section seam gap {gap:e} is open"
        );
    }
    // Just under: closed, so the vectors' seam is checked and refused.
    let sections: Vec<_> = (0..2)
        .map(|k| nearly_closed_section(k, next_down(lin)))
        .collect();
    match run(&sections, &ends, None) {
        Err(ConstructError::EndDerivativeNotJoined {
            end: LoftEnd::First,
            order: 1,
            joint: 2,
            ..
        }) => {}
        other => panic!("closed at next_down(linear): {other:?}"),
    }
    // Closed with the vectors' seam joined: accepted.
    assert!(
        run(
            &sections,
            &first_end(tangent_only(constant(3, 2, up()))),
            None
        )
        .is_ok()
    );
}

// ---- degree ----

#[test]
fn the_degree_may_be_sections_plus_conditions_minus_one() {
    // n = 3, s = 1, e = 1: at most 4.
    let ends = loft_ends(
        Some(tangent_only(constant(1, 2, up()))),
        Some(tangent_only(constant(1, 2, up()))),
    );
    let l = run(&lines(3), &ends, Some(4)).unwrap();
    assert_eq!(l.pieces()[0].surfaces[0].v_degree(), 4);
    match run(&lines(3), &ends, Some(5)) {
        Err(ConstructError::InvalidDegree {
            degree: 5,
            sections: 3,
        }) => {}
        other => panic!("{other:?}"),
    }
    match run(&lines(3), &ends, Some(0)) {
        Err(ConstructError::InvalidDegree { degree: 0, .. }) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_default_degree_counts_the_conditions_and_always_works_with_two_sections() {
    for (s, e) in [
        (0, 0),
        (1, 0),
        (0, 1),
        (1, 1),
        (2, 0),
        (0, 2),
        (2, 1),
        (1, 2),
        (2, 2),
    ] {
        let end = |orders: usize| {
            (orders > 0).then(|| {
                derivatives(
                    constant(1, 2, up()),
                    (orders == 2).then(|| constant(1, 2, up() * 0.5)),
                )
            })
        };
        let ends = loft_ends(end(s), end(e));
        let l = run(&lines(2), &ends, None).unwrap_or_else(|x| panic!("s={s} e={e}: {x:?}"));
        assert_eq!(
            l.pieces()[0].surfaces[0].v_degree(),
            3.min(2 + s + e - 1),
            "s={s} e={e}"
        );
    }
}

#[test]
fn an_end_may_take_degree_minus_one_derivatives_and_not_degree() {
    let both = derivatives(constant(1, 2, up()), Some(constant(1, 2, up() * 0.5)));
    // s = 2 needs degree >= 3.
    assert!(run(&lines(4), &first_end(both.clone()), Some(3)).is_ok());
    match run(&lines(4), &first_end(both.clone()), Some(2)) {
        Err(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::First,
            count: 2,
            degree: 2,
        }) => {}
        other => panic!("{other:?}"),
    }
    match run(&lines(4), &last_end(both.clone()), Some(2)) {
        Err(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::Last,
            count: 2,
            degree: 2,
        }) => {}
        other => panic!("{other:?}"),
    }
    // Both ends too many: the first is named.
    let ends = loft_ends(Some(both.clone()), Some(both));
    match run(&lines(4), &ends, Some(2)) {
        Err(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::First,
            ..
        }) => {}
        other => panic!("{other:?}"),
    }
    // One derivative at degree 1 is one too many.
    match run(
        &lines(3),
        &first_end(tangent_only(constant(1, 2, up()))),
        Some(1),
    ) {
        Err(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::First,
            count: 1,
            degree: 1,
        }) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_invalid_degree_is_reported_before_too_many_derivatives() {
    let both = derivatives(constant(1, 2, up()), Some(constant(1, 2, up() * 0.5)));
    // Degree 0 is invalid and also below s + 1.
    match run(&lines(3), &first_end(both), Some(0)) {
        Err(ConstructError::InvalidDegree { degree: 0, .. }) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_fewest_sections_for_a_chosen_degree_is_max_2_and_d_plus_1_minus_s_minus_e() {
    // (degree, s, e, fewest)
    let table = [
        (4, 1, 1, 3),
        (3, 2, 2, 2),
        (5, 1, 0, 5),
        (2, 1, 1, 2),
        (3, 0, 0, 4),
        (4, 2, 1, 2),
    ];
    for (d, s, e, fewest) in table {
        let end = |orders: usize| {
            (orders > 0).then(|| {
                derivatives(
                    constant(1, 2, up()),
                    (orders == 2).then(|| constant(1, 2, up() * 0.5)),
                )
            })
        };
        let ends = loft_ends(end(s), end(e));
        assert_eq!(
            fewest,
            2usize.max(d + 1 - s - e),
            "table row ({d}, {s}, {e})"
        );
        let l = run(&lines(fewest), &ends, Some(d))
            .unwrap_or_else(|x| panic!("d={d} s={s} e={e} n={fewest}: {x:?}"));
        assert_eq!(l.pieces()[0].surfaces[0].v_degree(), d);
        let below = fewest - 1;
        match run(&lines(below), &ends, Some(d)) {
            Err(ConstructError::InvalidDegree { degree, sections }) if below >= 2 => {
                assert_eq!((degree, sections), (d, below), "d={d} s={s} e={e}");
            }
            Err(ConstructError::TooFewSections { count: 1 }) if below == 1 => {}
            other => panic!("d={d} s={s} e={e} n={below}: {other:?}"),
        }
    }
}

#[test]
fn one_section_is_too_few_whatever_the_ends() {
    let ends = first_end(tangent_only(constant(1, 2, up())));
    assert!(matches!(
        run(&lines(1), &ends, None),
        Err(ConstructError::TooFewSections { count: 1 })
    ));
}

// ---- shapes and values of the given vectors ----

#[test]
fn the_number_of_segments_given_must_match_at_each_order() {
    let rows = constant(1, 2, up()); // the sections have two segments
    for (order, ends) in [
        (1, first_end(tangent_only(rows.clone()))),
        (
            2,
            last_end(derivatives(constant(2, 2, up()), Some(rows.clone()))),
        ),
    ] {
        match run(&bends(2), &ends, None) {
            Err(ConstructError::EndDerivativeSegments {
                order: o,
                expected: 2,
                found: 1,
                ..
            }) => assert_eq!(o, order),
            other => panic!("order {order}: {other:?}"),
        }
    }
}

#[test]
fn the_count_of_vectors_must_match_the_given_curves_control_points() {
    let mut rows = constant(2, 2, up());
    rows[1].push(up()); // three vectors for a two-point line
    match run(&bends(2), &first_end(tangent_only(rows)), None) {
        Err(ConstructError::EndDerivativeCount {
            end: LoftEnd::First,
            order: 1,
            segment: 1,
            expected: 2,
            found: 3,
        }) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_non_finite_component_is_refused_with_its_place() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for component in 0..3 {
            let mut c = [0.0, 0.0, 1.0];
            c[component] = bad;
            let mut rows = constant(1, 3, up());
            rows[0][2] = v(c[0], c[1], c[2]);
            let section: Vec<Vec<NurbsCurve>> = (0..2)
                .map(|k| vec![moved(&bezier_curve(2, 0.0, 1.0, 1.0), 0.0, 0.0, k as f64)])
                .collect();
            match run(&section, &first_end(tangent_only(rows)), None) {
                Err(ConstructError::NonFiniteEndDerivative {
                    end: LoftEnd::First,
                    order: 1,
                    segment: 0,
                    index: 2,
                }) => {}
                other => panic!("{bad} in component {component}: {other:?}"),
            }
        }
    }
}

// ---- the order of refusals ----

#[test]
fn counts_are_checked_before_non_finite_values_and_those_before_zero_tangents() {
    let sections = lines(2);
    // Zero tangent at index 0 and NaN at index 1: the NaN is reported.
    let mut rows = constant(1, 2, up());
    rows[0][0] = Vector3::ZERO;
    rows[0][1] = v(f64::NAN, 0.0, 1.0);
    assert!(matches!(
        run(&sections, &first_end(tangent_only(rows)), None),
        Err(ConstructError::NonFiniteEndDerivative { index: 1, .. })
    ));
    // A NaN in the first derivatives and a wrong count in the second: the count.
    let mut rows = constant(1, 2, up());
    rows[0][0] = v(f64::NAN, 0.0, 1.0);
    let ends = first_end(derivatives(rows, Some(constant(1, 3, up()))));
    assert!(matches!(
        run(&sections, &ends, None),
        Err(ConstructError::EndDerivativeCount { order: 2, .. })
    ));
    // Segments before counts, within an order.
    let ends = first_end(tangent_only(vec![vec![up(); 3], vec![up(); 3]]));
    assert!(matches!(
        run(&sections, &ends, None),
        Err(ConstructError::EndDerivativeSegments { order: 1, .. })
    ));
}

#[test]
fn the_first_end_is_checked_completely_before_the_last() {
    let sections = lines(2);
    let mut zero = constant(1, 2, up());
    zero[0][0] = Vector3::ZERO;
    let ends = loft_ends(
        Some(tangent_only(zero)),
        Some(tangent_only(constant(3, 2, up()))), // wrong segment count
    );
    assert!(matches!(
        run(&sections, &ends, None),
        Err(ConstructError::ZeroTangent {
            end: LoftEnd::First,
            ..
        })
    ));
    // And with the first end clean, the last end's error shows.
    let ends = loft_ends(
        Some(tangent_only(constant(1, 2, up()))),
        Some(tangent_only(constant(3, 2, up()))),
    );
    assert!(matches!(
        run(&sections, &ends, None),
        Err(ConstructError::EndDerivativeSegments {
            end: LoftEnd::Last,
            ..
        })
    ));
}

#[test]
fn the_vectors_are_checked_before_the_degree_and_the_sections_checks_before_the_vectors() {
    let mut zero = constant(1, 2, up());
    zero[0][0] = Vector3::ZERO;
    let ends = first_end(tangent_only(zero));
    // Degree 9 is invalid, but the zero tangent is reported first.
    assert!(matches!(
        run(&lines(2), &ends, Some(9)),
        Err(ConstructError::ZeroTangent { .. })
    ));
    // Too few sections, no segments, a segment mismatch: before any vector.
    assert!(matches!(
        run(&lines(1), &ends, None),
        Err(ConstructError::TooFewSections { .. })
    ));
    let none: Vec<Vec<NurbsCurve>> = vec![vec![], vec![]];
    assert!(matches!(
        run(&none, &ends, None),
        Err(ConstructError::NoSegments)
    ));
    let uneven = vec![line_section(0), bend_section(1)];
    assert!(matches!(
        run(&uneven, &ends, None),
        Err(ConstructError::SegmentCountMismatch { .. })
    ));
}

#[test]
fn an_unjoined_section_is_reported_before_unjoined_vectors() {
    let mut sections = bends(2);
    // Move segment 1 of section 0 a millimetre off its neighbour.
    sections[0][1] = moved(&sections[0][1], 0.0, 1.0, 0.0);
    let ends = first_end(tangent_only(joint_gap_rows(1.0)));
    assert!(matches!(
        run(&sections, &ends, None),
        Err(ConstructError::SectionNotJoined { .. })
    ));
}
