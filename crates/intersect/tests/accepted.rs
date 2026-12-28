//! Results that are right pass the checker, each of the ten cases by name,
//! and the checker looks at them in more than one way.

use crate::fixtures::{self, accepted, tol};
use crate::support::{CheckOptions, check_intersection, intersection_violations};

#[test]
fn every_hand_built_result_passes() {
    for (name, case) in accepted() {
        let violations = intersection_violations(
            case.first.as_ref(),
            case.second.as_ref(),
            &case.result,
            tol(),
            &CheckOptions::default(),
        );
        assert!(violations.is_empty(), "{name}: {violations:#?}");
    }
}

#[test]
fn check_intersection_returns_for_a_right_result() {
    let case = fixtures::plane_plane_line();
    check_intersection(
        case.first.as_ref(),
        case.second.as_ref(),
        &case.result,
        tol(),
        &CheckOptions::default(),
    );
}

#[test]
fn check_intersection_panics_for_a_wrong_result() {
    let case = fixtures::plane_plane_line();
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        check_intersection(
            case.first.as_ref(),
            case.second.as_ref(),
            &rcad_intersect::SurfaceIntersection::Empty,
            tol(),
            &CheckOptions::default(),
        );
    }));
    let message = *outcome
        .expect_err("an empty result for a line")
        .downcast::<String>()
        .unwrap();
    assert!(
        message.contains("intersection result rejected"),
        "{message}"
    );
}

#[test]
fn swapping_the_surfaces_keeps_a_symmetric_result_right() {
    let case = fixtures::plane_cylinder_two_lines();
    let swapped = fixtures::swapped(&case);
    let violations = intersection_violations(
        case.second.as_ref(),
        case.first.as_ref(),
        &swapped,
        tol(),
        &CheckOptions::default(),
    );
    assert!(violations.is_empty(), "{violations:#?}");
}

#[test]
fn two_lines_a_tolerance_from_touching_are_two_curves_not_one_reported_twice() {
    let case = fixtures::plane_nearly_tangent(1.1e-5);
    let violations = fixtures::violations_of(&case, &case.result);
    assert!(violations.is_empty(), "{violations:#?}");
}
