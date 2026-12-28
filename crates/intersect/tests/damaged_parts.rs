//! The oracle for the point and coincidence rules, one damage each.

use crate::fixtures::{self, Case, damaged, tol, violations_of};
use crate::support::{Violation, Which};
use geometry::{Point2, Point3};
use rcad_intersect::{CurveParameter, Facing, PointKind, SurfaceIntersection};

fn has(violations: &[Violation], wanted: impl Fn(&Violation) -> bool) -> bool {
    violations.iter().any(wanted)
}

fn isolated() -> Case {
    fixtures::plane_cylinder_isolated_point()
}

#[test]
fn a_point_off_the_first_surface_is_rejected() {
    let case = isolated();
    let result = damaged(&case.result, |_, points| {
        points[0].point = Point3::new(2.5, 0.0, 3.0)
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointOffSurface {
                point: 0,
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_point_off_the_second_surface_is_rejected() {
    let case = isolated();
    let result = damaged(&case.result, |_, points| {
        points[0].point = Point3::new(2.0, 0.5, 3.0)
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointOffSurface {
                point: 0,
                which: Which::Second,
                ..
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::PointOffSurface {
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn parameters_that_miss_the_point_are_rejected_on_each_surface() {
    let case = isolated();
    let first = damaged(&case.result, |_, points| {
        points[0].uv_first = Point2::new(1.0, 3.0)
    });
    let found = violations_of(&case, &first);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointParametersOff {
                point: 0,
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::PointParametersOff {
                which: Which::Second,
                ..
            }
        )),
        "{found:#?}"
    );
    let second = damaged(&case.result, |_, points| {
        points[0].uv_second = Point2::new(0.0, 2.0)
    });
    let found = violations_of(&case, &second);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointParametersOff {
                point: 0,
                which: Which::Second,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_point_with_parameters_outside_its_surface_is_rejected() {
    let case = isolated();
    let result = damaged(&case.result, |_, points| {
        points[0].uv_first = Point2::new(0.0, 30.0)
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointParametersOff {
                point: 0,
                which: Which::First,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn an_isolated_point_on_a_curve_is_rejected() {
    let case = fixtures::cylinder_cylinder_lens();
    let result = damaged(&case.result, |_, points| {
        points[0].kind = PointKind::Isolated
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointKindWrong { point: 0 }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_crossing_on_fewer_than_two_curves_is_rejected() {
    let case = fixtures::cylinder_cylinder_lens();
    let result = damaged(&case.result, |_, points| {
        points[1].on_curves.truncate(1);
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::PointKindWrong { point: 1 }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::PointKindWrong { point: 0 }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_crossing_listing_a_parameter_off_the_curve_is_rejected() {
    let case = fixtures::cylinder_cylinder_lens();
    let result = damaged(&case.result, |_, points| {
        points[0].on_curves[1] = CurveParameter::new(1, 0.0);
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CrossingNotOnCurve {
                point: 0,
                entry: 1,
                ..
            }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::CrossingNotOnCurve { entry: 0, .. }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_crossing_naming_a_curve_that_is_not_there_is_rejected() {
    let case = fixtures::cylinder_cylinder_lens();
    let result = damaged(&case.result, |_, points| {
        points[0].on_curves[1] = CurveParameter::new(7, 0.0);
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CrossingNotOnCurve {
                point: 0,
                entry: 1,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_crossing_with_a_parameter_outside_the_curve_is_rejected() {
    let case = fixtures::cylinder_cylinder_lens();
    let result = damaged(&case.result, |_, points| {
        points[0].on_curves[0] = CurveParameter::new(0, 99.0);
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CrossingNotOnCurve {
                point: 0,
                entry: 0,
                ..
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_missing_isolated_point_is_rejected() {
    let case = isolated();
    let found = violations_of(&case, &SurfaceIntersection::Empty);
    assert!(
        has(&found, |v| matches!(v, Violation::UnreportedContact { .. })),
        "{found:#?}"
    );
}

#[test]
fn coincidence_claimed_for_a_circle_is_rejected() {
    let case = fixtures::plane_cylinder_circle(0.0);
    let found = violations_of(&case, &SurfaceIntersection::coincident(Facing::Same, 0.0));
    assert!(
        has(&found, |v| matches!(v, Violation::FalseCoincident { .. })),
        "{found:#?}"
    );
}

#[test]
fn coincidence_claimed_for_planes_apart_is_rejected() {
    let case = fixtures::coincident_planes_apart(0.5);
    let found = violations_of(&case, &SurfaceIntersection::coincident(Facing::Same, 0.5));
    assert!(
        has(&found, |v| matches!(v, Violation::FalseCoincident { .. })),
        "{found:#?}"
    );
}

#[test]
fn a_deviation_below_what_was_measured_is_rejected() {
    let case = fixtures::coincident_planes_apart(tol().linear() / 2.0);
    let found = violations_of(&case, &SurfaceIntersection::coincident(Facing::Same, 0.0));
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::DeviationUnderstated { .. }
        )),
        "{found:#?}"
    );
    assert!(
        !has(&found, |v| matches!(v, Violation::FalseCoincident { .. })),
        "{found:#?}"
    );
}

#[test]
fn the_same_surface_reported_as_empty_is_rejected() {
    let case = fixtures::coincident_planes(false);
    let found = violations_of(&case, &SurfaceIntersection::Empty);
    assert!(
        has(&found, |v| matches!(v, Violation::MissedCoincidence)),
        "{found:#?}"
    );
}

#[test]
fn the_same_surface_reported_as_a_line_is_rejected() {
    let case = fixtures::coincident_planes(false);
    let line = fixtures::plane_plane_line();
    let found = violations_of(&case, &line.result);
    assert!(
        has(&found, |v| matches!(v, Violation::MissedCoincidence)),
        "{found:#?}"
    );
}

#[test]
fn the_wrong_facing_is_rejected_both_ways() {
    for (opposite, claimed) in [(false, Facing::Opposite), (true, Facing::Same)] {
        let case = fixtures::coincident_planes(opposite);
        let found = violations_of(&case, &SurfaceIntersection::coincident(claimed, 0.0));
        assert!(
            has(&found, |v| matches!(v, Violation::FacingWrong)),
            "{found:#?}"
        );
    }
}

#[test]
fn a_crossing_listing_one_curve_at_one_parameter_twice_is_rejected() {
    let case = fixtures::cylinder_cylinder_lens();
    let result = damaged(&case.result, |_, points| {
        let first = points[0].on_curves[0];
        points[0].on_curves[1] = first;
    });
    let found = violations_of(&case, &result);
    assert!(
        has(&found, |v| matches!(
            v,
            Violation::CrossingEntryRepeated {
                point: 0,
                entry: 1,
                of: 0
            }
        )),
        "{found:#?}"
    );
}

#[test]
fn a_crossing_listing_the_same_curve_at_two_parameters_is_not_repeated() {
    let case = fixtures::cylinder_cylinder_lens();
    let found = violations_of(&case, &case.result);
    assert!(
        !has(&found, |v| matches!(
            v,
            Violation::CrossingEntryRepeated { .. }
        )),
        "{found:#?}"
    );
}
