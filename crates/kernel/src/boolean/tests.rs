use super::*;
use crate::{Entry, Inventory};
use topology::{BodyRecord, IdSource, StableId};

const BOX: &str = include_str!("../../../topology/examples/data/box.json");

fn load_box() -> Body {
    let record: BodyRecord = serde_json::from_str(BOX).unwrap();
    Body::from_record(&record, IdSource::new(), Tolerance::default()).unwrap()
}

fn face(n: u64) -> EntityRef {
    EntityRef::face(StableId::new(n).unwrap())
}

fn edge(n: u64) -> EntityRef {
    EntityRef::edge(StableId::new(n).unwrap())
}

fn vertex(n: u64) -> EntityRef {
    EntityRef::vertex(StableId::new(n).unwrap())
}

fn message(fault: BooleanFault) -> String {
    fault.to_string()
}

#[test]
fn an_operand_that_fails_the_geometric_check_is_named_with_the_cause() {
    let body = load_box();
    let (handle, _) = body.edges().iter().next().unwrap();
    let error = GeometricError::Misfit(topology::Misfit {
        kind: topology::MisfitKind::VertexOffCurve,
        entity: topology::Entity::Edge(handle),
        distance: 0.5,
        parameter: 0.0,
    });
    let fault = BooleanFault::InvalidOperand {
        cause: InvalidOperandCause::Invalid {
            operand: Operand::First,
            error,
        },
    };
    assert_eq!(
        message(fault),
        format!("the first operand is not valid: {error}")
    );
}

#[test]
fn each_invalid_operand_cause_has_its_message() {
    let over = BooleanFault::InvalidOperand {
        cause: InvalidOperandCause::ToleranceOverLimit {
            operand: Operand::Second,
            entity: edge(7),
            stored: 0.5,
            limit: 0.25,
        },
    };
    assert_eq!(
        message(over),
        "the second operand has edge 7 with tolerance 0.5, over the limit 0.25"
    );
    let shared = BooleanFault::InvalidOperand {
        cause: InvalidOperandCause::SharedId { entity: vertex(3) },
    };
    assert_eq!(message(shared), "vertex 3 has the same ID in both operands");
}

#[test]
fn each_other_variant_has_its_message() {
    let cases = [
        (
            BooleanFault::ModelTooLarge {
                ratio: 2e11,
                limit: 1e11,
            },
            "the model is 200000000000 tolerances across, over the limit of 100000000000",
        ),
        (
            BooleanFault::GuardBandViolation {
                first: face(1),
                second: face(2),
                distance: 5e-6,
                limit: 1e-3,
            },
            "face 1 and face 2 are 0.000005 apart, within the limit of 0.001",
        ),
        (
            BooleanFault::SheetOperand {
                operand: Operand::First,
            },
            "the first operand is a sheet",
        ),
        (
            BooleanFault::VoidOperand {
                operand: Operand::Second,
                face: face(9),
            },
            "the second operand has a cavity, with face 9",
        ),
        (
            BooleanFault::VoidResult {},
            "the result would have a cavity",
        ),
        (
            BooleanFault::UnsupportedSurface { face: face(4) },
            "face 4 is neither a plane nor a cylinder",
        ),
        (
            BooleanFault::CoincidentFaces {
                first: face(1),
                second: face(2),
            },
            "face 1 and face 2 lie on one surface and overlap",
        ),
        (
            BooleanFault::EdgeOnFace {
                edge: edge(5),
                face: face(6),
            },
            "edge 5 lies in face 6",
        ),
        (
            BooleanFault::TangentContact {
                first: face(1),
                second: face(2),
            },
            "face 1 and face 2 touch without crossing",
        ),
        (
            BooleanFault::SingularIntersection {
                first: face(1),
                second: face(2),
            },
            "the intersection of face 1 and face 2 crosses itself",
        ),
        (
            BooleanFault::AmbiguousVertices {
                vertices: vec![vertex(1), vertex(2), vertex(3)],
            },
            "vertex 1, vertex 2 and vertex 3 are within tolerance in a chain",
        ),
        (
            BooleanFault::ToleranceExceeded {
                from: vec![edge(1), face(2)],
            },
            "a new entity from edge 1 and face 2 would pass the tolerance limit",
        ),
        (
            BooleanFault::NonManifoldResult { at: vec![edge(8)] },
            "the result is not a manifold at edge 8",
        ),
        (
            BooleanFault::BudgetExceeded {},
            "the step or retry budget ran out",
        ),
    ];
    for (fault, text) in cases {
        assert_eq!(message(fault), text);
    }
}

#[test]
fn one_entity_in_a_list_reads_as_a_single_one() {
    let fault = BooleanFault::AmbiguousVertices {
        vertices: vec![vertex(1)],
    };
    assert_eq!(message(fault), "vertex 1 is within tolerance in a chain");
}

#[test]
fn an_empty_list_of_entities_reads_as_nothing() {
    assert_eq!(names(&[]), "");
    assert_eq!(
        names(&[face(1), edge(2), vertex(3)]),
        "face 1, edge 2 and vertex 3"
    );
}

#[test]
fn the_error_prints_its_fault_and_hands_back_the_operands() {
    let (a, b) = (load_box(), load_box());
    let counts = |body: &Body| {
        (
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
        )
    };
    let expected = (counts(&a), counts(&b));
    let fault = BooleanFault::SheetOperand {
        operand: Operand::First,
    };
    let error = BooleanError::new(fault.clone(), a, b);
    assert_eq!(error.to_string(), "the first operand is a sheet");
    assert_eq!(error.fault(), &fault);
    let debug = format!("{error:?}");
    assert!(debug.contains("SheetOperand"), "{debug}");
    assert!(
        debug.contains(&format!("{} faces", expected.0.2)),
        "{debug}"
    );
    let (a, b) = error.into_operands();
    assert_eq!((counts(&a), counts(&b)), expected);
}

#[test]
fn the_result_hands_back_its_body() {
    let body = load_box();
    let faces = body.faces().len();
    let result = BooleanResult::new(body, Report::new());
    assert_eq!(result.body().faces().len(), faces);
    assert!(format!("{result:?}").contains(&format!("{faces} faces")));
    assert_eq!(result.into_body().faces().len(), faces);
}

#[test]
fn the_result_brings_its_report() {
    let body = load_box();
    let mut report = Report::new();
    for entity in Inventory::of(&body).iter() {
        report.set(entity, Entry::Kept);
    }
    let result = BooleanResult::new(body, report.clone());
    assert_eq!(*result.report(), report);
}
