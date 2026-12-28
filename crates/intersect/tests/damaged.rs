//! The oracle for the curve rules: each result below is a right one damaged
//! by hand in one way, and the checker names that way.

use crate::fixtures::{
    self, closed_form, damaged, exact_curve, line, tol, violations_of, with_curve,
};
use crate::support::{Violation, Which};
use geometry::Circle;

fn has(violations: &[Violation], wanted: impl Fn(&Violation) -> bool) -> bool {
    violations.iter().any(wanted)
}

#[test]
fn a_curve_off_the_first_surface_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        curves[0] = with_curve(&curves[0], line([0.0, -10.0, 0.5], [0.0, 1.0, 0.0], 20.0));
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CurveOffSurface {
                curve: 0,
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::CurveOffSurface {
                which: Which::Second,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_curve_off_the_second_surface_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        curves[0] = with_curve(&curves[0], line([0.5, -10.0, 0.0], [0.0, 1.0, 0.0], 20.0));
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CurveOffSurface {
                curve: 0,
                which: Which::Second,
                ..
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::CurveOffSurface {
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn an_error_below_what_was_measured_is_rejected() {
    let case = fixtures::plane_plane_line();
    let off = tol().linear() / 2.0;
    let result = damaged(&case.result, |curves, _| {
        curves[0] = with_curve(&curves[0], line([0.0, -10.0, off], [0.0, 1.0, 0.0], 20.0));
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::ErrorUnderstated { curve: 0, .. }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(v, Violation::CurveOffSurface { .. })),
        "{found:#?}"
    );
}

#[test]
fn a_pcurve_off_its_curve_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        curves[0].pcurve_second = closed_form(
            &line([0.0, -9.0, 0.0], [0.0, 1.0, 0.0], 20.0),
            case.second.as_ref(),
        );
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PcurveOffCurve {
                curve: 0,
                which: Which::Second,
                ..
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::PcurveOffCurve {
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_pcurve_outside_its_surface_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        curves[0].pcurve_first = closed_form(
            &line([20.0, -10.0, 0.0], [0.0, 1.0, 0.0], 20.0),
            case.first.as_ref(),
        );
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PcurveOutsideDomain {
                curve: 0,
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_pcurve_with_another_domain_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        curves[0].pcurve_second = closed_form(
            &line([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], 15.0),
            case.second.as_ref(),
        );
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PcurveDomainDiffers {
                curve: 0,
                which: Which::Second
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::PcurveDomainDiffers {
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_line_flagged_closed_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| curves[0].closed = true);
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::ClosedFlagWrong {
                curve: 0,
                claimed: true
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_circle_flagged_open_is_rejected() {
    let case = fixtures::plane_cylinder_circle(0.0);
    let result = damaged(&case.result, |curves, _| curves[0].closed = false);
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::ClosedFlagWrong {
                curve: 0,
                claimed: false
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_missing_line_is_rejected_against_the_sign_grid() {
    let case = fixtures::plane_cylinder_two_lines();
    let result = damaged(&case.result, |curves, _| {
        curves.pop();
    });
    let found = violations_of(&case, &result);
    let missing: Vec<_> = found
        .iter()
        .filter_map(|v| match v {
            Violation::BranchMissing { at } => Some(at.x),
            _ => None,
        })
        .collect();
    assert!(!missing.is_empty(), "{found:#?}");
    assert!(
        missing.iter().all(|x| (x + 2.0).abs() < 1e-6),
        "{missing:?}"
    );
}

#[test]
fn an_empty_result_for_a_crossing_is_rejected() {
    let case = fixtures::plane_cylinder_circle(0.0);
    let found = violations_of(&case, &rcad_intersect::SurfaceIntersection::Empty);
    assert!(
        has(&found, |v| matches!(v, Violation::BranchMissing { .. })),
        "{found:#?}"
    );
}

#[test]
fn a_crossing_where_the_surface_patch_ends_is_not_missing() {
    let case = fixtures::plane_cylinder_apart();
    assert_eq!(violations_of(&case, &case.result), vec![]);
}

#[test]
fn a_missing_touching_line_is_rejected() {
    let case = fixtures::plane_cylinder_touching_line();
    let found = violations_of(&case, &rcad_intersect::SurfaceIntersection::Empty);
    assert!(
        has(&found, |v| matches!(v, Violation::UnreportedContact { .. })),
        "{found:#?}"
    );
}

#[test]
fn a_curve_reported_twice_is_rejected() {
    let case = fixtures::plane_cylinder_two_lines();
    let result = damaged(&case.result, |curves, _| {
        let again = curves[0].clone();
        curves.push(again);
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::DuplicateBranch { curve: 2, of: 0 }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::DuplicateBranch { curve: 1, .. }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_found_result_with_nothing_in_it_is_rejected() {
    let case = fixtures::plane_plane_line();
    let mut result = case.result.clone();
    if let rcad_intersect::SurfaceIntersection::Found { curves, points, .. } = &mut result {
        curves.clear();
        points.clear();
    }
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(v, Violation::FoundWithNoParts)),
        "{found:#?}"
    );
}

#[test]
fn a_circle_and_an_arc_of_it_are_told_apart_by_the_closed_flag() {
    let case = fixtures::plane_cylinder_circle(0.0);
    let arc = Circle::new(
        fixtures::frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        fixtures::range(0.0, 1.5),
        tol(),
    )
    .unwrap();
    let curve = exact_curve(arc, case.first.as_ref(), case.second.as_ref(), true);
    let result = damaged(&case.result, |curves, _| curves[0] = curve);
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::ClosedFlagWrong {
                curve: 0,
                claimed: true
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_surface_the_checker_has_no_closed_form_for_is_refused() {
    let case = fixtures::plane_plane_line();
    let sphere = geometry::Sphere::new(
        fixtures::frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        1.0,
        fixtures::range(0.0, 1.0),
        fixtures::range(-0.5, 0.5),
        tol(),
    )
    .unwrap();
    let found = crate::support::intersection_violations(
        case.first.as_ref(),
        &sphere,
        &case.result,
        tol(),
        &crate::support::CheckOptions::default(),
    );
    assert_eq!(
        found,
        vec![Violation::Unsupported {
            which: Which::Second
        }]
    );
}

#[test]
fn a_missing_zero_on_a_grid_node_is_a_missing_branch() {
    let case = fixtures::plane_plane_line();
    let found = violations_of(&case, &rcad_intersect::SurfaceIntersection::Empty);
    assert!(
        has(&found, |v| matches!(v, Violation::BranchMissing { .. })),
        "{found:#?}"
    );
}

#[test]
fn a_pcurve_that_cannot_be_evaluated_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        curves[0].pcurve_second =
            std::sync::Arc::new(fixtures::Unevaluable(curves[0].pcurve_second.clone()));
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PcurveUnevaluable {
                curve: 0,
                which: Which::Second
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::PcurveUnevaluable {
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_curve_that_cannot_be_evaluated_is_rejected() {
    let case = fixtures::plane_plane_line();
    let result = damaged(&case.result, |curves, _| {
        let inner = curves[0].curve.clone();
        curves[0] = with_curve(&curves[0], fixtures::UnevaluableCurve(inner));
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CurveUnevaluable { curve: 0 }
        )),
        "{found:#?}"
    );
}
