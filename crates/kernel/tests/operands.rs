//! The preconditions of a boolean (docs/plan.md P5-19): what `check_operands`
//! refuses, in which order, naming which entities, and where each limit is.
//!
//! The bodies are boxes from `test-bodies`. A box side that is a power of two
//! and a tolerance that is a power of two make every coordinate and limit
//! exact, so a test can stand exactly at a limit and one ulp each side of it.
//! The 3-4-5 oracle for distances is in `numeric`'s tests of `within_or_at`,
//! where points can be set anywhere; a box has its sides along the axes.

use geometry::{Frame, Line, Line2, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use rcad_kernel::{
    BooleanError, BooleanFault, BooleanOptions, EntityRef, InvalidOperandCause, Operand,
    check_operands,
};
use std::sync::Arc;
use test_bodies::block;
use topology::{Body, EdgeGeometry, GeometricError, IdSource};

fn tolerance(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-11).unwrap()
}

fn options(linear: f64) -> BooleanOptions {
    BooleanOptions::default().with_tolerance(tolerance(linear))
}

/// A box from `origin` to `origin + size`, along the axes.
fn boxed(size: [f64; 3], origin: [f64; 3], linear: f64) -> Body {
    let t = tolerance(linear);
    let frame = Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    block(size, &frame, t).unwrap().body
}

/// The two bodies as copies on one ID source, so that they share no ID.
fn apart(a: &Body, b: &Body) -> (Body, Body) {
    let ids = IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(a).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(b).unwrap();
    (first, second)
}

fn vertex_ids(body: &Body) -> Vec<u64> {
    let mut ids: Vec<_> = body
        .vertices()
        .iter()
        .map(|(h, _)| body.vertices().id(h).unwrap().get())
        .collect();
    ids.sort();
    ids
}

fn lowest_vertex(body: &Body) -> EntityRef {
    EntityRef::vertex(topology::StableId::new(vertex_ids(body)[0]).unwrap())
}

fn unwrap_error(result: Result<(Body, Body), BooleanError>) -> BooleanError {
    match result {
        Err(error) => error,
        Ok(_) => panic!("the operands were accepted"),
    }
}

/// The fault of a refused pair, after checking that both operands came back as
/// they went in.
fn refused(first: Body, second: Body, options: BooleanOptions) -> BooleanFault {
    let before = (vertex_ids(&first), vertex_ids(&second));
    let error = unwrap_error(check_operands(first, second, options));
    let fault = error.fault().clone();
    let (first, second) = error.into_operands();
    assert_eq!((vertex_ids(&first), vertex_ids(&second)), before);
    fault
}

fn accepted(first: Body, second: Body, options: BooleanOptions) {
    let before = (vertex_ids(&first), vertex_ids(&second));
    let (first, second) = check_operands(first, second, options).unwrap();
    assert_eq!((vertex_ids(&first), vertex_ids(&second)), before);
}

fn cause(fault: BooleanFault) -> InvalidOperandCause {
    match fault {
        BooleanFault::InvalidOperand { cause, .. } => cause,
        other => panic!("not InvalidOperand: {other:?}"),
    }
}

fn two_boxes() -> (Body, Body) {
    apart(
        &boxed([10.0, 20.0, 30.0], [0.0, 0.0, 0.0], 1e-5),
        &boxed([10.0, 20.0, 30.0], [5.0, 5.0, 5.0], 1e-5),
    )
}

// Overlapping boxes are not the preconditions' business.
#[test]
fn two_valid_solids_pass_and_come_back_unchanged() {
    let (a, b) = two_boxes();
    accepted(a, b, BooleanOptions::default());
}

#[test]
fn a_sheet_is_refused_by_operand() {
    let (mut a, b) = two_boxes();
    a.set_kind(topology::BodyKind::Sheet);
    assert!(matches!(
        refused(a, b, BooleanOptions::default()),
        BooleanFault::SheetOperand {
            operand: Operand::First,
            ..
        }
    ));
    let (a, mut b) = two_boxes();
    b.set_kind(topology::BodyKind::Sheet);
    assert!(matches!(
        refused(a, b, BooleanOptions::default()),
        BooleanFault::SheetOperand {
            operand: Operand::Second,
            ..
        }
    ));
}

// A body that fails `validate()`: one face's sense turned against its loops.
#[test]
fn a_body_that_fails_validation_is_refused_with_the_cause() {
    let (mut a, b) = two_boxes();
    let (face, _) = a.faces().iter().next().unwrap();
    a.set_face_sense(face, false).unwrap();
    match cause(refused(a, b, BooleanOptions::default())) {
        InvalidOperandCause::Invalid { operand, error, .. } => {
            assert_eq!(operand, Operand::First);
            assert!(matches!(error, GeometricError::Structure(_)), "{error:?}");
        }
        other => panic!("{other:?}"),
    }
    let (a, mut b) = two_boxes();
    let (face, _) = b.faces().iter().next().unwrap();
    b.set_face_sense(face, false).unwrap();
    match cause(refused(a, b, BooleanOptions::default())) {
        InvalidOperandCause::Invalid { operand, .. } => assert_eq!(operand, Operand::Second),
        other => panic!("{other:?}"),
    }
}

// S9. Until voids are modelled the wall of a cavity counts as a shell that is
// inside out.
#[test]
fn an_operand_that_is_inside_out_or_has_a_cavity_is_refused() {
    let ids = IdSource::new();
    let mut hollow = Body::new(ids.clone());
    let mut wall = Body::new(ids);
    let outside = boxed([10.0; 3], [0.0; 3], 1e-5);
    hollow.copy_from_with_new_ids(&outside).unwrap();
    let hole = boxed([4.0; 3], [3.0; 3], 1e-5);
    wall.copy_from_with_new_ids(&hole).unwrap();
    wall.invert().unwrap();
    hollow.copy_from(&wall).unwrap();

    for body in [hollow, wall] {
        let (a, b) = apart(&boxed([10.0; 3], [100.0, 0.0, 0.0], 1e-5), &body);
        match cause(refused(a, b, BooleanOptions::default())) {
            InvalidOperandCause::Invalid { operand, error, .. } => {
                assert_eq!(operand, Operand::Second);
                let inside_out = matches!(error, GeometricError::ShellInsideOut { .. });
                assert!(inside_out, "{error:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}

// The limit is `max_entity_linear`, 1e-4 for the default tolerance. A stored
// value exactly at it passes (`<=`), one ulp over is refused.
#[test]
fn a_vertex_tolerance_is_checked_at_the_growth_limit() {
    let limit = Tolerance::default().max_entity_linear();
    assert_eq!(limit, 1e-4);
    for (stored, passes) in [
        (limit.next_down(), true),
        (limit, true),
        (limit.next_up(), false),
    ] {
        let (mut a, b) = two_boxes();
        let (vertex, _) = a.vertices().iter().nth(3).unwrap();
        let id = a.vertices().id(vertex).unwrap();
        a.set_vertex_tolerance(vertex, Some(stored)).unwrap();
        let result = check_operands(a, b, BooleanOptions::default());
        if passes {
            assert!(result.is_ok(), "{stored:e}");
        } else {
            let fault = unwrap_error(result).fault().clone();
            match cause(fault) {
                InvalidOperandCause::ToleranceOverLimit {
                    operand,
                    entity,
                    stored: found,
                    limit: shown,
                    ..
                } => {
                    assert_eq!(operand, Operand::First);
                    assert_eq!(entity, EntityRef::vertex(id));
                    assert_eq!(found, stored);
                    assert_eq!(shown, limit);
                }
                other => panic!("{other:?}"),
            }
        }
    }
}

#[test]
fn an_edge_tolerance_is_checked_at_the_growth_limit_in_the_second_operand() {
    let limit = Tolerance::default().max_entity_linear();
    for (stored, passes) in [(limit, true), (limit.next_up(), false)] {
        let (a, mut b) = two_boxes();
        let (edge, _) = b.edges().iter().nth(5).unwrap();
        let id = b.edges().id(edge).unwrap();
        b.set_edge_tolerance(edge, Some(stored)).unwrap();
        let result = check_operands(a, b, BooleanOptions::default());
        if passes {
            assert!(result.is_ok(), "{stored:e}");
        } else {
            match cause(unwrap_error(result).fault().clone()) {
                InvalidOperandCause::ToleranceOverLimit {
                    operand, entity, ..
                } => {
                    assert_eq!(operand, Operand::Second);
                    assert_eq!(entity, EntityRef::edge(id));
                }
                other => panic!("{other:?}"),
            }
        }
    }
}

// The limit comes from the operation's tolerance, not the default: a value that
// is far over the default's limit passes under a looser tolerance.
#[test]
fn the_growth_limit_follows_the_operations_tolerance() {
    let (mut a, b) = two_boxes();
    let (vertex, _) = a.vertices().iter().next().unwrap();
    a.set_vertex_tolerance(vertex, Some(5e-4)).unwrap();
    assert!(matches!(
        cause(refused(
            a.duplicate(),
            b.duplicate(),
            BooleanOptions::default()
        )),
        InvalidOperandCause::ToleranceOverLimit { .. }
    ));
    accepted(a, b, options(1e-4));
}

#[test]
fn bodies_with_an_id_in_common_are_refused_naming_it() {
    let a = boxed([10.0, 20.0, 30.0], [0.0, 0.0, 0.0], 1e-5);
    let b = a.duplicate();
    let fault = refused(a.duplicate(), b, BooleanOptions::default());
    match cause(fault) {
        InvalidOperandCause::SharedId { entity, .. } => assert_eq!(entity, lowest_vertex(&a)),
        other => panic!("{other:?}"),
    }
}

#[test]
fn two_independent_boxes_each_with_the_first_ids_share_them() {
    let a = boxed([10.0, 20.0, 30.0], [0.0, 0.0, 0.0], 1e-5);
    let b = boxed([10.0, 20.0, 30.0], [40.0, 0.0, 0.0], 1e-5);
    assert!(matches!(
        cause(refused(a, b, BooleanOptions::default())),
        InvalidOperandCause::SharedId { .. }
    ));
}

#[test]
fn the_checks_run_in_order_and_the_first_operand_goes_first() {
    // Sheet before tolerance before validity before shared IDs.
    let (mut a, mut b) = two_boxes();
    b.set_kind(topology::BodyKind::Sheet);
    let (vertex, _) = a.vertices().iter().next().unwrap();
    a.set_vertex_tolerance(vertex, Some(1.0)).unwrap();
    assert!(matches!(
        refused(a, b, BooleanOptions::default()),
        BooleanFault::SheetOperand {
            operand: Operand::Second,
            ..
        }
    ));
    let (mut a, mut b) = two_boxes();
    for body in [&mut a, &mut b] {
        let (vertex, _) = body.vertices().iter().next().unwrap();
        body.set_vertex_tolerance(vertex, Some(1.0)).unwrap();
    }
    match cause(refused(a, b, BooleanOptions::default())) {
        InvalidOperandCause::ToleranceOverLimit { operand, .. } => {
            assert_eq!(operand, Operand::First)
        }
        other => panic!("{other:?}"),
    }
    // A tolerance over the limit is named as that, not as an invalid body.
    let (mut a, b) = two_boxes();
    let (face, _) = a.faces().iter().next().unwrap();
    a.set_face_sense(face, false).unwrap();
    let (edge, _) = a.edges().iter().next().unwrap();
    a.set_edge_tolerance(edge, Some(1.0)).unwrap();
    assert!(matches!(
        cause(refused(a, b, BooleanOptions::default())),
        InvalidOperandCause::ToleranceOverLimit { .. }
    ));
}

/// The size, in tolerances, that a pair of boxes spans; 2^-17 makes the limit
/// `1e11 * 2^-17` exact.
const LINEAR: f64 = 7.62939453125e-6;
const LIMIT: f64 = 762939.453125;

fn size_of(first: Body, second: Body) -> Result<(), BooleanFault> {
    check_operands(first, second, options(LINEAR))
        .map(|_| ())
        .map_err(|e| e.fault().clone())
}

#[test]
fn the_constants_of_the_size_tests_are_exact() {
    assert_eq!(LINEAR, 2.0f64.powi(-17));
    assert_eq!(tolerance(LINEAR).max_extent(), LIMIT);
}

// An extent of exactly 1e11 tolerances is accepted (`<=`); one ulp over is
// refused, along each axis.
#[test]
fn a_size_of_exactly_1e11_tolerances_is_accepted_and_one_ulp_over_is_refused() {
    for axis in 0..3 {
        let side = |long: f64| {
            let mut size = [1.0; 3];
            size[axis] = long;
            size
        };
        let small = boxed([1.0; 3], [0.0; 3], LINEAR);
        let at = boxed(side(LIMIT), [0.0; 3], LINEAR);
        let (a, b) = apart(&at, &small);
        assert_eq!(size_of(a, b), Ok(()), "axis {axis}");
        let (a, b) = apart(&small, &at);
        assert_eq!(size_of(a, b), Ok(()), "axis {axis}");

        let under = boxed(side(LIMIT.next_down()), [0.0; 3], LINEAR);
        let (a, b) = apart(&under, &small);
        assert_eq!(size_of(a, b), Ok(()), "axis {axis}");

        let over = boxed(side(LIMIT.next_up()), [0.0; 3], LINEAR);
        let (a, b) = apart(&over, &small);
        match size_of(a, b) {
            Err(BooleanFault::ModelTooLarge { ratio, limit, .. }) => {
                assert_eq!(limit, 1e11);
                assert!(ratio > limit, "{ratio}");
            }
            other => panic!("axis {axis}: {other:?}"),
        }
    }
}

// The extent is of both operands together: two boxes of 1 each, their far
// corners exactly the limit apart.
#[test]
fn the_size_is_of_both_operands_together() {
    let near = boxed([1.0; 3], [0.0; 3], LINEAR);
    let far = |x: f64| boxed([1.0; 3], [x, 0.0, 0.0], LINEAR);
    let (a, b) = apart(&near, &far(LIMIT - 1.0));
    assert_eq!(size_of(a, b), Ok(()));
    let (a, b) = apart(&near, &far((LIMIT - 1.0).next_up()));
    assert!(matches!(
        size_of(a, b),
        Err(BooleanFault::ModelTooLarge { .. })
    ));
}

// The extent is the largest side of the box around the vertices, not its
// diagonal: a square of the limit's side has a diagonal of 1.41 times it.
#[test]
fn the_size_is_the_largest_side_and_not_the_diagonal() {
    let square = boxed([LIMIT, LIMIT, 1.0], [0.0; 3], LINEAR);
    let small = boxed([1.0; 3], [0.0; 3], LINEAR);
    let (a, b) = apart(&square, &small);
    assert_eq!(size_of(a, b), Ok(()));
}

/// A box with one side of `side` and the others large, to a tolerance of 1.
fn guarded(side: f64) -> (Body, Body) {
    apart(
        &boxed([side, 200.0, 300.0], [0.0; 3], 1.0),
        &boxed([500.0, 500.0, 500.0], [1000.0, 0.0, 0.0], 1.0),
    )
}

// Features are kept MORE than 100 tolerances apart: exactly 100 is refused
// (`<=`), one ulp over is accepted.
#[test]
fn vertices_exactly_100_tolerances_apart_are_refused_and_one_ulp_over_is_accepted() {
    let (a, b) = guarded(100.0);
    match refused(a, b, options(1.0)) {
        BooleanFault::GuardBandViolation {
            distance, limit, ..
        } => {
            assert_eq!(distance, 100.0);
            assert_eq!(limit, 100.0);
        }
        other => panic!("{other:?}"),
    }
    let (a, b) = guarded(100.0f64.next_down());
    assert!(matches!(
        refused(a, b, options(1.0)),
        BooleanFault::GuardBandViolation { .. }
    ));
    let (a, b) = guarded(100.0f64.next_up());
    accepted(a, b, options(1.0));
}

// The band is measured from the operation's tolerance: the same box is clear
// at a tighter tolerance and refused at a looser one.
#[test]
fn the_guard_band_follows_the_operations_tolerance() {
    let (a, b) = guarded(100.0);
    accepted(a.duplicate(), b.duplicate(), options(0.5));
    assert!(matches!(
        refused(a, b, options(1.0)),
        BooleanFault::GuardBandViolation { .. }
    ));
}

// The pair is named by stable ID, the lower first, and it is a real edge of the
// box: the same two vertices on every call.
#[test]
fn a_guard_band_violation_names_the_two_vertices() {
    let (a, b) = guarded(100.0);
    let vertices = a.vertices();
    let ends: Vec<_> = vertices
        .iter()
        .map(|(h, v)| (vertices.id(h).unwrap(), v.position()))
        .collect();
    let first_fault = refused(a.duplicate(), b.duplicate(), options(1.0));
    let BooleanFault::GuardBandViolation { first, second, .. } = first_fault.clone() else {
        panic!("{first_fault:?}");
    };
    assert!(first.id < second.id);
    assert_eq!(first.kind, rcad_kernel::Kind::Vertex);
    assert_eq!(second.kind, rcad_kernel::Kind::Vertex);
    let at = |entity: EntityRef| ends.iter().find(|(id, _)| *id == entity.id).unwrap().1;
    let (p, q) = (at(first), at(second));
    assert_eq!((p.y, p.z), (q.y, q.z));
    assert_eq!((p.x - q.x).abs(), 100.0);
    assert_eq!(refused(a, b, options(1.0)), first_fault);
}

// The second operand's own vertices are checked too, and the band does not
// reach across operands: boxes that touch are not a violation of it.
#[test]
fn the_second_operand_is_checked_and_operands_may_touch() {
    let a = boxed([200.0, 200.0, 200.0], [0.0; 3], 1.0);
    let b = boxed([100.0, 300.0, 300.0], [0.0, 0.0, 0.0], 1.0);
    let (a, b) = apart(&a, &b);
    let first_operand = vertex_ids(&a);
    match refused(a, b, options(1.0)) {
        BooleanFault::GuardBandViolation { first, second, .. } => {
            for entity in [first, second] {
                assert!(!first_operand.contains(&entity.id.get()));
            }
        }
        other => panic!("{other:?}"),
    }
    let a = boxed([200.0, 200.0, 200.0], [0.0; 3], 1.0);
    let b = boxed([300.0, 300.0, 300.0], [200.0, 0.0, 0.0], 1.0);
    let (a, b) = apart(&a, &b);
    accepted(a, b, options(1.0));
}

/// Splits the first edge of `body` at the fraction `at` of its length, and
/// returns the new vertex's ID. The body is a box, so every curve is a line.
fn split_near_start(body: &mut Body, at: f64) -> topology::StableId {
    // A line shorter than the tolerance needs a finer one to be made.
    let t = tolerance(1e-9);
    let (edge, _) = body.edges().iter().next().unwrap();
    let curve = body.edges().get(edge).unwrap().curve();
    let line = curve.as_any().downcast_ref::<Line>().unwrap();
    let domain = curve.domain();
    let s = domain.start() + at * domain.length();
    let position = curve.evaluate(s).unwrap();
    let (own, back) = {
        let own = body.edges().get(edge).unwrap().halfedge();
        (own, body.halfedges().get(own).unwrap().twin())
    };
    let ranges = [
        ParameterRange::new(domain.start(), s).unwrap(),
        ParameterRange::new(s, domain.end()).unwrap(),
    ];
    let halves = ranges.map(|range| {
        let pcurve = |h| {
            let p = body.halfedges().get(h).unwrap().pcurve().unwrap();
            let p = p.as_any().downcast_ref::<Line2>().unwrap();
            Arc::new(Line2::new(p.origin(), p.velocity(), range).unwrap()) as Arc<_>
        };
        EdgeGeometry {
            curve: Arc::new(Line::new(line.origin(), line.direction(), range, t).unwrap()),
            along: pcurve(own),
            against: pcurve(back),
        }
    });
    let [first, second] = halves;
    let onward = body
        .split_edge_make_vertex(edge, position, first, second)
        .unwrap();
    let vertex = body.halfedges().get(onward).unwrap().origin();
    body.vertices().id(vertex).unwrap()
}

fn vertex_by_id(body: &Body, id: topology::StableId) -> topology::Handle<topology::Vertex> {
    body.vertices().handle(id).unwrap()
}

// A short edge makes two vertices that coincide, and a body can be valid with
// them. They are not "features meant to be apart", so the band skips them.
#[test]
fn vertices_that_coincide_are_not_a_guard_band_violation() {
    let mut a = boxed([10.0, 20.0, 30.0], [0.0; 3], 1e-5);
    split_near_start(&mut a, 5e-7);
    assert!(a.validate_geometry(Tolerance::default()).is_ok());
    let (a, b) = apart(&a, &boxed([10.0; 3], [100.0, 0.0, 0.0], 1e-5));
    accepted(a, b, BooleanOptions::default());
}

// Two vertices 5e-5 apart are clear of each other at the session's 1e-5, so
// they are inside the band. A stored tolerance of 1e-4 on one makes them
// coincide at the larger of the two, which skips them.
#[test]
fn a_stored_vertex_tolerance_widens_the_coincidence_the_band_skips() {
    let make = |stored: Option<f64>| {
        let mut a = boxed([10.0, 20.0, 30.0], [0.0; 3], 1e-5);
        let id = split_near_start(&mut a, 5e-6);
        let vertex = vertex_by_id(&a, id);
        a.set_vertex_tolerance(vertex, stored).unwrap();
        assert!(a.validate_geometry(Tolerance::default()).is_ok());
        apart(&a, &boxed([10.0; 3], [100.0, 0.0, 0.0], 1e-5))
    };
    let (a, b) = make(None);
    assert!(matches!(
        refused(a, b, BooleanOptions::default()),
        BooleanFault::GuardBandViolation { .. }
    ));
    let (a, b) = make(Some(1e-4));
    accepted(a, b, BooleanOptions::default());
    // Under the stored value the pair is still apart.
    let (a, b) = make(Some(4.9e-5));
    assert!(matches!(
        refused(a, b, BooleanOptions::default()),
        BooleanFault::GuardBandViolation { .. }
    ));
}
