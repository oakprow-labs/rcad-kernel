//! The check before a boolean returns (docs/plan.md P5-30).
//!
//! Which way out a result is, is also asked of rays from outside, which count
//! crossings and need no volume.

use super::history::recorded;
use super::same::pairs;
use super::unrelated_ids::numbered_after;
use super::*;
use crate::boolean::run::{Failure, RunError, Why, checked, refusal, run};
use crate::face_groups::FaceGroupError;
use crate::face_groups::choose::ChooseError;
use crate::new_arcs::NewArcError;
use crate::split_faces::SplitFaceError;
use crate::{BooleanFault, BooleanOptions, BooleanResult, InvalidOperandCause, Report};
use serde_json::Value;
use std::collections::{BTreeMap, HashMap};
use topology::{Entity, Fault, GeometricError, Misfit, MisfitKind, ValidationError};

mod unevaluable;

fn options() -> BooleanOptions {
    BooleanOptions::default().with_tolerance(tolerance())
}

fn run_on(operation: Operation, solids: [&Solid; 2]) -> Result<BooleanResult, RunError> {
    let [first, second] = on_one_source(solids.map(|solid| &solid.body), 0);
    run(operation, first, second, options())
}

/// Whether rays from outside go into and out of each shell in turn, and in first.
/// A ray that is in doubt says nothing, and every shell must be met by one that
/// is not.
fn right_way_out_by_rays(body: &Body, tolerance: Tolerance) -> bool {
    let Some(solid) = locate_solid::Solid::new(body, tolerance).unwrap() else {
        assert!(body.shells().is_empty());
        return true;
    };
    let corners: HashMap<_, _> = body
        .shells()
        .iter()
        .map(|(shell, faces)| (shell, corners(body, faces.faces())))
        .collect();
    let all: Vec<_> = corners.values().flatten().copied().collect();
    let size = |at: &[Point3]| at.iter().map(|&p| (p - at[0]).length()).fold(0.0, f64::max);
    let far = 4.0 * size(&all).max(1.0);
    let mut rng = Rng::new(7);
    let mut unseen: BTreeMap<_, _> = body
        .shells()
        .iter()
        .map(|(shell, _)| (body.shells().id(shell).unwrap(), shell))
        .collect();
    let mut sure = 0;
    for _ in 0..2000 {
        if unseen.is_empty() && sure >= 8 {
            return true;
        }
        // Through a point near a corner of a shell that no ray has met.
        let shell = unseen.values().next().copied();
        let at = shell.map_or(&all, |shell| &corners[&shell]);
        let near = at[rng.below(at.len() as u64) as usize];
        let other = at[rng.below(at.len() as u64) as usize];
        let mut off = || 2.0 * rng.unit() - 1.0;
        let aim = near
            + (other - near) * off().abs()
            + Vector3::new(off(), off(), off()) * (0.2 * size(at));
        let way = Vector3::new(off(), off(), off());
        let way = way * way.length().recip();
        let found = solid.seen_from(aim - way * far, way).unwrap();
        let Some(crossings) = found.filter(|crossings| !crossings.is_empty()) else {
            continue;
        };
        sure += 1;
        for (i, (face, outwards)) in crossings.into_iter().enumerate() {
            if outwards != (i % 2 == 1) {
                return false;
            }
            let shell = body.faces().get(face).unwrap().shell();
            unseen.remove(&body.shells().id(shell).unwrap());
        }
    }
    panic!(
        "{} shells were not seen, {sure} rays were sure",
        unseen.len()
    );
}

/// Where the loops of these faces have their vertices.
fn corners(body: &Body, faces: &[Handle<Face>]) -> Vec<Point3> {
    let mut found = Vec::new();
    for &face in faces {
        let face = body.faces().get(face).unwrap();
        for &bound in [face.outer_loop()].iter().chain(face.inner_loops()) {
            for side in around(body, bound) {
                let vertex = body.halfedges().get(side).unwrap().origin();
                found.push(body.vertices().get(vertex).unwrap().position());
            }
        }
    }
    found
}

fn assert_seen_from_outside(body: &Body, tolerance: Tolerance) {
    assert!(right_way_out_by_rays(body, tolerance));
}

fn has_cavity(body: &Body) -> bool {
    let mut shells = body.shells().iter();
    shells.any(|(shell, _)| body.signed_shell_volume(shell).unwrap().value() < 0.0)
}

/// That the check passes what `case` made, or calls it a cavity if a shell is
/// inside out. Nothing is checked where there is no history to hand it.
pub(super) fn assert_checked(case: &Case, made: &Assembled) {
    let Ok(recorded) = recorded(case, made) else {
        return;
    };
    let [first, second] = case.bodies.each_ref().map(Body::duplicate);
    let report = recorded.1.clone();
    match checked(recorded, first, second, tolerance()) {
        Ok(result) => {
            assert_eq!(*result.report(), report);
            assert!(!has_cavity(&made.body));
            assert_eq!(counts(result.body()), counts(&made.body));
            assert_seen_from_outside(result.body(), tolerance());
        }
        Err(RunError::Refused(error)) => {
            assert_eq!(*error.fault(), BooleanFault::VoidResult {});
            assert!(has_cavity(&made.body));
        }
        Err(error) => panic!("{error:?}"),
    }
}

/// Why a run gave no result, and that the operands are as they were.
fn why(found: Result<BooleanResult, RunError>, operands: &[Body; 2]) -> Why {
    let (why, [first, second]) = match found {
        Ok(result) => panic!("{result:?}"),
        Err(RunError::Refused(error)) => {
            let fault = error.fault().clone();
            (Why::Fault(fault), error.into_operands().into())
        }
        Err(RunError::Failed { failure, operands }) => (Why::Failed(*failure), (*operands).into()),
    };
    assert_eq!(
        [&first, &second].map(record),
        operands.each_ref().map(record)
    );
    why
}

/// The answer of the check to `body`, as if a boolean had made it.
fn check(body: Body, tolerance: Tolerance) -> Result<BooleanResult, Why> {
    let operands = overlapping();
    let [first, second] = operands.each_ref().map(Body::duplicate);
    let made = Assembled {
        body,
        arcs: vec![],
        vertices: vec![],
    };
    match checked((made, Report::new()), first, second, tolerance) {
        Ok(result) => Ok(result),
        found => Err(why(found, &operands)),
    }
}

fn overlapping() -> [Body; 2] {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]);
    on_one_source([&first.body, &second.body], 0)
}

fn invalid(body: Body) -> GeometricError {
    match check(body, tolerance()) {
        Err(Why::Failed(Failure::Invalid(error))) => error,
        found => panic!("{found:?}"),
    }
}

fn structure(body: Body) -> Fault {
    match invalid(body) {
        GeometricError::Structure(error) => error.fault,
        error => panic!("{error}"),
    }
}

fn misfit(body: Body) -> MisfitKind {
    match invalid(body) {
        GeometricError::Misfit(misfit) => misfit.kind,
        error => panic!("{error}"),
    }
}

fn cube() -> Body {
    boxed(&world(), [0.0; 3], [8.0; 3]).body
}

fn first_face(body: &Body) -> Handle<Face> {
    body.faces().iter().next().unwrap().0
}

#[test]
fn a_box_in_a_box_leaves_a_cavity_only_where_the_small_one_is_taken_out() {
    for scale in [1.0 / 16.0, 1.0, 1000.0] {
        for to in near(scale) {
            let s = |x: f64| [x * scale; 3];
            let big = boxed(&to, s(0.0), s(8.0));
            let small = boxed(&to, s(3.0), s(5.0));
            let volume = |result: Result<BooleanResult, RunError>| {
                let result = result.unwrap();
                assert_seen_from_outside(result.body(), tolerance());
                measures(result.body(), 512.0 * scale.powi(3))[0] / scale.powi(3)
            };
            for solids in [[&big, &small], [&small, &big]] {
                let union = volume(run_on(Operation::Union, solids));
                assert!((union - 512.0).abs() < 1e-6, "{union}");
                let both = volume(run_on(Operation::Intersection, solids));
                assert!((both - 8.0).abs() < 1e-6, "{both}");
            }
            assert!(volume(run_on(Operation::Subtraction, [&small, &big])).abs() < 1e-9);
            let operands = on_one_source([&big.body, &small.body], 0);
            let [first, second] = operands.each_ref().map(Body::duplicate);
            let found = run(Operation::Subtraction, first, second, options());
            assert_eq!(
                why(found, &operands),
                Why::Fault(BooleanFault::VoidResult {})
            );
        }
    }
}

// The second opinion can tell the two ways apart.
#[test]
fn rays_from_outside_see_a_shell_that_is_inside_out() {
    let mut body = cube();
    assert!(right_way_out_by_rays(&body, tolerance()));
    body.invert().unwrap();
    assert!(!right_way_out_by_rays(&body, tolerance()));
}

#[test]
fn several_lumps_and_nothing_pass() {
    let cube = || boxed(&world(), [0.0; 3], [8.0; 3]);
    let slab = boxed(&world(), [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0]);
    let apart = boxed(&world(), [9.0; 3], [11.0; 3]);
    for (other, operation, shells, volume) in [
        (&slab, Operation::Subtraction, 2, 384.0),
        (&apart, Operation::Union, 2, 520.0),
        (&apart, Operation::Intersection, 0, 0.0),
    ] {
        let result = run_on(operation, [&cube(), other]).unwrap();
        assert_eq!(result.body().shells().len(), shells);
        assert!((measures(result.body(), 600.0)[0] - volume).abs() < 1e-6);
        assert_seen_from_outside(result.body(), tolerance());
    }
}

#[test]
fn the_results_of_the_pairs_of_the_assembly_pass_or_have_a_cavity() {
    for [a, b] in pairs() {
        for solids in [[&a, &b], [&b, &a]] {
            let case = Case::new(solids);
            for operation in OPERATIONS {
                case.make(operation).unwrap();
            }
        }
    }
}

#[test]
fn a_result_of_run_carries_the_report_of_its_steps() {
    let solids = [
        boxed(&world(), [0.0; 3], [8.0; 3]),
        boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]),
    ];
    let solids = solids.each_ref();
    for operation in OPERATIONS {
        // Both start a source of IDs, so the new IDs are the same too.
        let case = Case::new(solids);
        let made = case.with(&case.chosen(operation)).unwrap();
        let (_, report) = recorded(&case, &made).unwrap();
        assert!(report != Report::new());
        let result = run_on(operation, solids).unwrap();
        assert_eq!(*result.report(), report, "{operation:?}");
    }
}

#[test]
fn a_box_beside_a_cube_is_joined_to_it() {
    let cube_solid = boxed(&world(), [0.0; 3], [8.0; 3]);
    let beside = boxed(&world(), [8.0, 1.0, 1.0], [12.0, 5.0, 5.0]);
    let [first, second] = on_one_source([&cube_solid.body, &beside.body], 0);
    let result = run(Operation::Union, first, second, options()).unwrap();
    assert_eq!(counts(result.body()), [16, 24, 11, 12, 1, 0]);
}

#[test]
fn a_box_flush_in_a_side_of_a_cube_is_joined_to_it() {
    let flush = boxed(&world(), [4.0, 1.0, 1.0], [8.0, 5.0, 5.0]);
    let [first, second] = on_one_source([&cube(), &flush.body], 0);
    let result = run(Operation::Union, first, second, options()).unwrap();
    // The cube, with the outline of the box on one side.
    assert_eq!(counts(result.body()), [12, 16, 7, 8, 1, 0]);
}

#[test]
fn what_a_step_refuses_hands_the_operands_back() {
    let cube_solid = boxed(&world(), [0.0; 3], [8.0; 3]);
    let fault = |other: &Solid, operation| {
        let operands = on_one_source([&cube_solid.body, &other.body], 0);
        let [first, second] = operands.each_ref().map(Body::duplicate);
        why(run(operation, first, second, options()), &operands)
    };
    // A side of one within what it stores of a side of the other, and further
    // from it than the tolerance, found with the new vertices.
    let mut flush = boxed(&world(), [4.0, 1.0, 1.0], [8.0 - 2.0 * T, 5.0, 5.0]);
    flush.body = stored(&flush.body, 3.0 * T);
    let found = fault(&flush, Operation::Union);
    assert!(
        matches!(found, Why::Fault(BooleanFault::EdgeOnFace { .. })),
        "{found:?}"
    );
    // A corner that rests on a face, found by the assembly.
    let place = touching::on_its_corner(&world(), [3.0, 5.0, 8.0], true);
    let resting = boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]);
    let found = fault(&resting, Operation::Union);
    assert!(
        matches!(found, Why::Fault(BooleanFault::NonManifoldResult { .. })),
        "{found:?}"
    );
    // The same ID in both, found before any step.
    let operands = [cube(), cube()];
    let [first, second] = operands.each_ref().map(Body::duplicate);
    let found = why(run(Operation::Union, first, second, options()), &operands);
    assert!(
        matches!(
            found,
            Why::Fault(BooleanFault::InvalidOperand {
                cause: InvalidOperandCause::SharedId { .. }
            })
        ),
        "{found:?}"
    );
}

// No variant of `BooleanFault` says that the two bodies have unrelated sources.
#[test]
fn what_a_step_cannot_do_and_the_boolean_does_not_name_is_told_too() {
    let first = cube();
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]).body;
    let second = numbered_after(&second, 0);
    let operands = [numbered_after(&first, 1000), second];
    let [first, second] = operands.each_ref().map(Body::duplicate);
    let found = why(run(Operation::Union, first, second, options()), &operands);
    assert!(
        matches!(found, Why::Failed(Failure::Assemble(_))),
        "{found:?}"
    );
}

#[test]
fn an_empty_body_passes() {
    let result = check(Body::new(IdSource::new()), tolerance()).unwrap();
    assert!(result.body().faces().is_empty());
}

#[test]
fn a_body_that_validate_refuses_is_refused_with_its_fault() {
    check(cube(), tolerance()).unwrap();

    let mut body = cube();
    body.remove_face(first_face(&body)).unwrap();
    assert_eq!(structure(body), Fault::FreeEdgeOnSolid);

    let mut body = cube();
    let face = first_face(&body);
    let sense = body.faces().get(face).unwrap().same_sense();
    body.set_face_sense(face, !sense).unwrap();
    assert_eq!(structure(body), Fault::WrongLoopWinding);

    let mut body = cube();
    let face = first_face(&body);
    let own = body.faces().id(face).unwrap();
    body.set_parents(Entity::Face(face), &[own]).unwrap();
    assert_eq!(structure(body), Fault::SelfParent);

    let mut body = cube();
    let vertex = body.vertices().iter().next().unwrap().0;
    body.set_vertex_tolerance(vertex, Some(1.0)).unwrap();
    assert_eq!(structure(body), Fault::ToleranceTooLoose);

    // One vertex reaches its three neighbours, which do not reach each other.
    let mut body = boxed(&world(), [0.0; 3], [8.0 * T; 3]).body;
    let vertex = body.vertices().iter().next().unwrap().0;
    body.set_vertex_tolerance(vertex, Some(9.0 * T)).unwrap();
    assert_eq!(structure(body), Fault::CoincidenceNotTransitive);

    // The loop of one face folded onto a line.
    let body = edited(&cube(), |record| {
        for side in sides_of_first_face(record) {
            let line = &mut record["halfedges"][side]["pcurve"];
            for part in ["origin", "velocity"] {
                let at = &mut line[part];
                let sum = at["u"].as_f64().unwrap() + at["v"].as_f64().unwrap();
                *at = serde_json::json!({"u": sum, "v": 0.0});
            }
        }
    });
    assert_eq!(structure(body), Fault::DegenerateLoop);

    assert_eq!(structure(there_and_back(&cube())), Fault::LoopTooThin);

    // Too fast to evaluate at the end of its range.
    let body = edited(&cube(), |record| {
        for side in sides_of_first_face(record) {
            let line = &mut record["halfedges"][side]["pcurve"];
            line["velocity"] = serde_json::json!({"u": 1.7e308, "v": 0.0});
        }
    });
    assert_eq!(structure(body), Fault::NonFinitePosition);
}

/// The body with the loop of its first face running over one half circle and
/// back, side by side, so that it encloses nothing.
fn there_and_back(body: &Body) -> Body {
    edited(body, |record| {
        for (i, side) in sides_of_first_face(record).into_iter().enumerate() {
            let id = record["halfedges"][side]["id"].clone();
            let edges = record["edges"].as_array().unwrap();
            let along = edges.iter().any(|edge| edge["halfedge"] == id);
            // Over the top either way: from the right anticlockwise, or from
            // the left clockwise.
            let (from, winding) = if (i % 2 == 0) == along {
                (2.0, "CounterClockwise")
            } else {
                (-2.0, "Clockwise")
            };
            record["halfedges"][side]["pcurve"] = serde_json::json!({
                "kind": "Circle2",
                "centre": {"u": 4.0, "v": 4.0},
                "start": {"u": from, "v": 0.0},
                "winding": winding,
                "domain": {"start": 0.0, "end": PI},
            });
        }
    })
}

/// The body with its record changed by hand, and loaded again.
fn edited(body: &Body, change: impl FnOnce(&mut Value)) -> Body {
    let mut saved = serde_json::to_value(body.record().unwrap()).unwrap();
    change(&mut saved);
    let saved = serde_json::from_value(saved).unwrap();
    Body::from_record(&saved, IdSource::new(), tolerance()).unwrap()
}

/// Where the halfedges of the first face are in the record, in loop order.
fn sides_of_first_face(record: &Value) -> Vec<usize> {
    let halfedges = record["halfedges"].as_array().unwrap();
    let place = |id: &Value| halfedges.iter().position(|h| h["id"] == *id).unwrap();
    let outer = &record["faces"][0]["outer"];
    let loops = record["loops"].as_array().unwrap();
    let bound = loops.iter().find(|l| l["id"] == *outer).unwrap();
    let mut sides = vec![place(&bound["boundary"]["HalfEdges"])];
    loop {
        let next = place(&halfedges[sides[sides.len() - 1]]["next"]);
        if next == sides[0] {
            return sides;
        }
        sides.push(next);
    }
}

fn add(number: &mut Value, by: f64) {
    *number = (number.as_f64().unwrap() + by).into();
}

/// Moves the straight p-curve of a halfedge by `far` to the left of where it runs,
/// which is into the face for an outer loop.
fn shifted(line: &mut Value, far: f64) {
    let [u, v] = ["u", "v"].map(|k| line["velocity"][k].as_f64().unwrap());
    let length = u.hypot(v);
    add(&mut line["origin"]["u"], -v / length * far);
    add(&mut line["origin"]["v"], u / length * far);
}

#[test]
fn shapes_that_do_not_fit_are_refused_with_their_misfit() {
    let spoiled = |change: &dyn Fn(&mut Value, &[usize])| {
        misfit(edited(&cube(), |record| {
            let sides = sides_of_first_face(record);
            change(record, &sides);
        }))
    };
    let range = spoiled(&|record, sides| {
        let line = &mut record["halfedges"][sides[0]]["pcurve"];
        add(&mut line["domain"]["end"], 1.0);
    });
    assert_eq!(range, MisfitKind::PcurveRange);

    // The whole loop, so that it winds as before.
    let outside = spoiled(&|record, sides| {
        for &side in sides {
            let line = &mut record["halfedges"][side]["pcurve"];
            add(&mut line["origin"]["u"], 1000.0);
        }
    });
    assert_eq!(outside, MisfitKind::PcurveOutsideSurface);

    let vertex = spoiled(&|record, _| add(&mut record["vertices"][0]["position"]["x"], 2.0 * T));
    assert_eq!(vertex, MisfitKind::VertexOffCurve);

    let off = spoiled(&|record, sides| {
        shifted(&mut record["halfedges"][sides[0]]["pcurve"], 2.0 * T);
    });
    assert_eq!(off, MisfitKind::PcurveOffCurve);

    // Each of two that meet is within the tolerance of its edge, and they are
    // 0.9 √2 tolerances apart.
    let apart = spoiled(&|record, sides| {
        for &side in &sides[..2] {
            shifted(&mut record["halfedges"][side]["pcurve"], 0.9 * T);
        }
    });
    assert_eq!(apart, MisfitKind::PcurvesApart);

    // A way round a circle of radius 1 from the corner and back.
    let collapsed = spoiled(&|record, _| {
        // One that runs along its curve starts at the start of its range.
        let along = record["edges"][0]["halfedge"].clone();
        let halfedges = record["halfedges"].as_array_mut().unwrap();
        let side = halfedges
            .iter_mut()
            .find(|side| side["id"] == along)
            .unwrap();
        let corner = side["pcurve"].clone();
        let [u, v] = ["u", "v"].map(|k| corner["origin"][k].as_f64().unwrap());
        let [du, dv] = ["u", "v"].map(|k| corner["velocity"][k].as_f64().unwrap());
        let from = corner["domain"]["start"].as_f64().unwrap();
        let [u, v] = [u + du * from, v + dv * from];
        // Into the face, to the left of the side and along it.
        let length = du.hypot(dv);
        let way = [(du - dv) / length, (dv + du) / length].map(|x| x / 2.0_f64.sqrt());
        let circle = serde_json::json!({
            "kind": "Circle2",
            "centre": {"u": u + way[0], "v": v + way[1]},
            "start": {"u": -way[0], "v": -way[1]},
            "winding": "CounterClockwise",
            "domain": {"start": 0.0, "end": std::f64::consts::TAU},
        });
        side["collapsed_side"] = serde_json::json!({
            "pcurve": circle,
            "reversed": false,
        });
    });
    assert_eq!(collapsed, MisfitKind::CollapsedSideOffVertex);
}

// Faults in the links of a body have no damaged body here: a record that has one
// does not load, and the operators of `topology` are there to keep the links
// whole. So each error is also made by hand.
#[test]
fn every_error_of_the_checks_but_those_of_the_way_out_is_an_invalid_result() {
    use Fault::*;
    let entity = Entity::Face(first_face(&cube()));
    let faults = [
        DanglingHandle,
        OwnerMismatch,
        LoopNotClosed,
        BoundaryNotClosed,
        WireEdge,
        PinchedBoundary,
        TwinNotReciprocal,
        EdgeMismatch,
        InconsistentWinding,
        VertexMismatch,
        EulerPoincare,
        NonManifoldVertex,
        ShellNotConnected,
        CoincidenceNotTransitive,
        NonFinitePosition,
        ToleranceTooLoose,
        WrongLoopWinding,
        DegenerateLoop,
        LoopTooThin,
        FreeEdgeOnSolid,
        SelfParent,
    ];
    let structure =
        faults.map(|fault| GeometricError::Structure(ValidationError { fault, entity }));
    let unevaluable = GeometricError::Misfit(Misfit {
        kind: MisfitKind::NotEvaluable,
        entity,
        distance: f64::INFINITY,
        parameter: 0.0,
    });
    for error in structure.into_iter().chain([unevaluable]) {
        assert_eq!(refusal(error), Why::Failed(Failure::Invalid(error)));
    }
}

#[test]
fn the_steps_and_the_check_work_at_the_tolerance_of_the_options() {
    // A small box whose top is half a tolerance under that of the big one, which
    // at a finer tolerance is clear of it and leaves a cavity.
    let big = cube();
    let subtracted = |gap: f64| {
        let small = boxed(&world(), [3.0; 3], [5.0, 5.0, 8.0 - gap]).body;
        let operands = on_one_source([&big, &small], 0);
        let [first, second] = operands.each_ref().map(Body::duplicate);
        (
            run(Operation::Subtraction, first, second, options()),
            operands,
        )
    };
    let (found, operands) = subtracted(2.0 * T);
    assert_eq!(
        why(found, &operands),
        Why::Fault(BooleanFault::VoidResult {})
    );
    // An open pocket: the small box is flush with the top.
    let found = subtracted(0.5 * T).0.unwrap();
    assert_eq!(found.body().faces().len(), 11);

    // An operand that is sound only at the tolerance asked for, whose faces are
    // all kept as they are.
    let loose = edited(&big, |record| {
        let side = sides_of_first_face(record)[0];
        shifted(&mut record["halfedges"][side]["pcurve"], 0.5 * T);
    });
    assert!(loose.validate_geometry(Tolerance::default()).is_err());
    let apart = boxed(&world(), [9.0; 3], [11.0; 3]).body;
    let [first, second] = on_one_source([&loose, &apart], 0);
    let result = run(Operation::Union, first, second, options()).unwrap();
    assert_eq!(result.body().shells().len(), 2);
}

// No two solids are known that bring each of these out of its step.
#[test]
fn a_fault_of_a_step_is_the_fault_of_the_boolean() {
    let fault = BooleanFault::VoidResult {};
    let told = [
        Why::from(NewArcError::Fault(fault.clone())),
        Why::from(SplitFaceError::Fault(fault.clone())),
        Why::from(ChooseError::Groups(FaceGroupError::Fault(fault.clone()))),
    ];
    for found in told {
        assert_eq!(found, Why::Fault(fault.clone()));
    }
}

/// A plate 8 by 8 at `height`, so thin that its sides are a rounding apart.
const THIN: f64 = 1.0 / 1_099_511_627_776.0;

fn fine() -> Tolerance {
    Tolerance::new(THIN / 2.0, 1e-11).unwrap()
}

fn plate(height: f64, inverted: bool) -> Body {
    let up = Vector3::new(0.0, 0.0, 1.0);
    let right = Vector3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, height), up, right, fine()).unwrap();
    let mut body = block([8.0, 8.0, THIN], &frame, fine()).unwrap().body;
    if inverted {
        body.invert().unwrap();
    }
    body
}

// The error of the volume grows with the distance from the origin and the volume
// does not, so there are two heights one step apart where it stops being known.
#[test]
fn a_shell_is_judged_by_its_sign_only_where_its_volume_is_over_its_error() {
    for inverted in [false, true] {
        let decided = |height: f64| {
            let body = plate(height, inverted);
            let (shell, _) = body.shells().iter().next().unwrap();
            body.signed_shell_volume(shell).is_ok()
        };
        let (mut near, mut far) = (1024.0, 2047.0);
        assert!(decided(near) && !decided(far));
        while near.next_up() < far {
            let middle = f64::midpoint(near, far);
            if decided(middle) {
                near = middle;
            } else {
                far = middle;
            }
        }
        match check(plate(near, inverted), fine()) {
            Ok(_) => assert!(!inverted),
            Err(found) => {
                assert!(inverted);
                assert_eq!(found, Why::Fault(BooleanFault::VoidResult {}));
            }
        }
        match check(plate(far, inverted), fine()) {
            Err(Why::Failed(Failure::Undecided(_))) => {}
            found => panic!("{found:?}"),
        }
    }
}

/// Random boxes, and drums in every other pair, that pass through each other.
#[test]
fn random_results_that_pass_agree_with_the_solids() {
    let mut passed = 0;
    for seed in 100..106 {
        let mut random = Placements::new(seed, 50.0, tolerance()).unwrap();
        let mut rng = Rng::new(seed);
        let mut solid = |round: bool| {
            let to = turned(&mut random, 3.0);
            let mut size = || 2.0 + 5.0 * rng.unit();
            if round {
                let half = 0.5 * size();
                drum(&to, [0.0, 0.0, -half], [0.5 * size(), 2.0 * half], 0.0)
            } else {
                let half = [size(), size(), size()].map(|s| 0.5 * s);
                boxed(&to, half.map(|h| -h), half)
            }
        };
        let [a, b] = [solid(false), solid(seed % 2 == 1)];
        for operation in OPERATIONS {
            let Ok(result) = run_on(operation, [&a, &b]) else {
                continue;
            };
            let about = (world().origin(), 6.0);
            let shapes = [&a.shape, &b.shape];
            assert_membership(result.body(), operation, shapes, about, (&mut rng, 40));
            assert_seen_from_outside(result.body(), tolerance());
            passed += 1;
        }
    }
    assert!(passed >= 12, "{passed}");
}
