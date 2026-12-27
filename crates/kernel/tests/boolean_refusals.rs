//! What the public boolean refuses, with which fault, and that every refusal
//! hands back both operands as they were.

use crate::boolean::{boxed, boxed_at, corner_boxes, drum, saved, upright};
use crate::extrude::{at, polygon, profile, rectangle, up};
use geometry::{Point3, Vector3};
use kernel::{
    BooleanFault, BooleanOptions, EntityRef, InvalidOperandCause, Kind, Operand, Operation,
    boolean, extrude_sheet, revolve_solid,
};
use numeric::Tolerance;
use std::error::Error;
use topology::{Body, BodyRecord, IdSource};

/// The fault of the boolean, which must hand both operands back as they were,
/// and whether the error has a source.
fn refused_with(
    a: Body,
    b: Body,
    operation: Operation,
    options: BooleanOptions,
) -> (BooleanFault, bool) {
    let before = [saved(&a), saved(&b)];
    let Err(error) = boolean(a, b, operation, options) else {
        panic!("{operation:?} gave a result");
    };
    let fault = error.fault().clone();
    let source = error.source().is_some();
    assert_eq!(error.to_string(), fault.to_string());
    let (a, b) = error.into_operands();
    assert_eq!([saved(&a), saved(&b)], before, "{fault:?}");
    (fault, source)
}

fn refused(a: Body, b: Body, operation: Operation) -> BooleanFault {
    refused_with(a, b, operation, BooleanOptions::default()).0
}

/// Whether the name is of an entity of the body.
fn has(body: &Body, entity: EntityRef) -> bool {
    kernel::Inventory::of(body).iter().any(|of| of == entity)
}

#[test]
fn a_sheet_is_refused() {
    let [a, _] = corner_boxes();
    let outline = profile(rectangle().curves);
    let sheet = extrude_sheet(&outline, up(3.0), Tolerance::default(), IdSource::new()).unwrap();
    let fault = refused(a, sheet.body().duplicate(), Operation::Union);
    assert!(
        matches!(
            fault,
            BooleanFault::SheetOperand {
                operand: Operand::Second,
                ..
            }
        ),
        "{fault:?}"
    );
}

#[test]
fn a_result_with_a_cavity_is_refused() {
    let ids = IdSource::new();
    let large = boxed(&ids, [0.0; 3], [10.0; 3]);
    let small = boxed(&ids, [2.0; 3], [4.0; 3]);
    let fault = refused(large, small, Operation::Subtraction);
    assert!(
        matches!(fault, BooleanFault::VoidResult { .. }),
        "{fault:?}"
    );
}

#[test]
fn bodies_that_share_an_id_are_refused() {
    let [a, _] = corner_boxes();
    let copy = a.duplicate();
    let fault = refused(a, copy, Operation::Union);
    assert!(
        matches!(
            fault,
            BooleanFault::InvalidOperand {
                cause: InvalidOperandCause::SharedId { .. },
                ..
            }
        ),
        "{fault:?}"
    );
}

// Faces on one plane, and a boss that stands on a face. The docs promise a
// typed error and no more.
#[test]
fn flush_and_stacked_bodies_are_refused() {
    for high in [[20.0, 10.0, 10.0], [18.0, 8.0, 8.0]] {
        let ids = IdSource::new();
        let a = boxed(&ids, [0.0; 3], [10.0; 3]);
        let b = boxed(&ids, [10.0, high[1] - 10.0, high[2] - 10.0], high);
        for operation in [Operation::Union, Operation::Subtraction] {
            let [a, b] = [a.duplicate(), b.duplicate()];
            assert!(boolean(a, b, operation, BooleanOptions::default()).is_err());
        }
    }
}

#[test]
fn equal_cylinders_that_cross_are_refused() {
    let ids = IdSource::new();
    let a = upright(&ids, 2.0, 8.0, [0.0, 0.0, -4.0]);
    let b = drum(
        &ids,
        2.0,
        8.0,
        [-4.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    );
    refused(a, b, Operation::Union);
}

// Two walls of parallel axes that touch along a line.
#[test]
fn walls_that_touch_are_refused() {
    let ids = IdSource::new();
    let a = upright(&ids, 3.0, 10.0, [0.0; 3]);
    let b = upright(&ids, 2.0, 10.0, [5.0, 0.0, 3.0]);
    let fault = refused(a, b, Operation::Union);
    assert!(
        matches!(fault, BooleanFault::TangentContact { .. }),
        "{fault:?}"
    );
}

/// A wall of radius 1.5 across one of radius 3, from outside, the two `over`
/// into each other, and the fault of their union.
fn walls_into_each_other(over: f64) -> ([Body; 2], BooleanFault, bool) {
    let ids = IdSource::new();
    let a = upright(&ids, 3.0, 10.0, [0.0; 3]);
    let b = drum(
        &ids,
        1.5,
        12.0,
        [-6.0, 4.5 - over, 5.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    );
    let operands = [a.duplicate(), b.duplicate()];
    let (fault, source) = refused_with(a, b, Operation::Union, BooleanOptions::default());
    (operands, fault, source)
}

// By the tolerance, the step that meets the two walls has no curve for them.
#[test]
fn a_pair_of_faces_that_is_not_solved_is_named_first_operand_first() {
    let (operands, fault, source) = walls_into_each_other(Tolerance::default().linear());
    let BooleanFault::UnsupportedPair { first, second, .. } = fault else {
        panic!("{fault:?}");
    };
    assert_eq!([first.kind, second.kind], [Kind::Face; 2]);
    assert!(has(&operands[0], first) && has(&operands[1], second));
    assert!(source);
}

// By hardly more, no step can tell the sliver from a touch. Which of the two
// faults says so is not promised.
#[test]
fn a_result_that_cannot_be_vouched_for_names_operand_entities() {
    let (operands, fault, source) = walls_into_each_other(1.1 * Tolerance::default().linear());
    let named = match fault {
        BooleanFault::Unsolved { at, .. } => at,
        BooleanFault::UnsupportedPair { first, second, .. } => vec![first, second],
        other => panic!("{other:?}"),
    };
    assert!(!named.is_empty());
    for entity in named {
        assert!(operands.iter().any(|body| has(body, entity)), "{entity:?}");
    }
    assert!(source);
}

/// Each body saved and loaded on its own, from a source of its own.
fn loaded(body: &Body) -> Body {
    let saved = serde_json::to_string(&body.record().unwrap()).unwrap();
    let saved: BodyRecord = serde_json::from_str(&saved).unwrap();
    Body::from_record(&saved, IdSource::new(), Tolerance::default()).unwrap()
}

#[test]
fn bodies_of_unrelated_id_sources_whose_numbers_clash_are_refused() {
    let [a, b] = corner_boxes();
    let fault = refused(loaded(&a), loaded(&b), Operation::Subtraction);
    assert!(
        matches!(
            fault,
            BooleanFault::InvalidOperand {
                cause: InvalidOperandCause::UnrelatedIdSources { .. },
                ..
            }
        ),
        "{fault:?}"
    );
}

/// Boxes side by side, with a gap between a face of each.
fn gap(d: f64, t: Tolerance) -> [Body; 2] {
    let ids = IdSource::new();
    [
        boxed_at(&ids, [0.0; 3], [8.0; 3], t),
        boxed_at(&ids, [8.0 + d, 0.0, 0.0], [16.0, 8.0, 8.0], t),
    ]
}

// The limit is 100 tolerances: exactly at it is refused, as `GuardBandViolation`
// has it. A tolerance and sides that are powers of two make it exact.
#[test]
fn a_gap_of_at_most_a_hundred_tolerances_is_refused() {
    let linear = 2f64.powi(-10);
    let t = Tolerance::new(linear, 1e-11).unwrap();
    let options = BooleanOptions::default().with_tolerance(t);
    let limit = 100.0 * linear;
    // The gap is what is left of 8 + d, so step by the spacing there.
    let ulp = 8f64.next_up() - 8.0;
    for d in [limit - ulp, limit] {
        let [a, b] = gap(d, t);
        let (fault, source) = refused_with(a, b, Operation::Union, options.clone());
        assert!(
            matches!(fault, BooleanFault::GuardBandViolation { .. }),
            "{d}: {fault:?}"
        );
        assert!(!source);
    }
    let [a, b] = gap(limit + ulp, t);
    let made = boolean(a, b, Operation::Union, options).unwrap();
    assert_eq!(made.body().shells().len(), 2);
}

#[test]
fn a_cone_far_from_the_other_body_is_refused() {
    let ids = IdSource::new();
    let a = boxed(&ids, [0.0; 3], [2.0; 3]);
    let fault = refused(a, cone(&ids), Operation::Union);
    assert!(
        matches!(fault, BooleanFault::UnsupportedSurface { .. }),
        "{fault:?}"
    );
}

/// A ring with a sloping side, turned about an axis far from the origin.
fn cone(ids: &IdSource) -> Body {
    let corners = [at(101.0, 0.0), at(103.0, 0.0), at(101.0, 2.0)];
    let outline = profile(polygon(&corners));
    let axis = Vector3::new(0.0, 1.0, 0.0);
    let origin = Point3::new(100.0, 0.0, 0.0);
    let (t, ids) = (Tolerance::default(), ids.clone());
    revolve_solid(&outline, origin, axis, std::f64::consts::TAU, t, ids)
        .unwrap()
        .body()
        .duplicate()
}

#[test]
fn a_model_that_is_too_large_is_refused() {
    let ids = IdSource::new();
    let a = boxed(&ids, [-9e5, 0.0, 0.0], [-9e5 + 1.0, 1.0, 1.0]);
    let b = boxed(&ids, [9e5, 0.0, 0.0], [9e5 + 1.0, 1.0, 1.0]);
    let fault = refused(a, b, Operation::Union);
    assert!(
        matches!(fault, BooleanFault::ModelTooLarge { .. }),
        "{fault:?}"
    );
}
