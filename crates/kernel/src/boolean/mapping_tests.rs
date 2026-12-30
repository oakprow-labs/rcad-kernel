//! Every private failure as the public fault that stands for it, the rows that
//! no public call reaches among them.

use super::run::Failure;
use super::*;
use crate::ReportError;
use crate::assemble::AssembleError;
use crate::face_groups::FaceGroupError;
use crate::face_groups::choose::{ChooseError, Side};
use crate::locate::LocateError;
use crate::locate_solid::PointInSolidError;
use crate::new_arcs::NewArcError;
use crate::new_vertices::NewVertexError;
use crate::split_edges::SplitError;
use crate::split_faces::SplitFaceError;
use geometry::{GeometryError, Point3};
use intersect::IntersectError;
use nurbs::NurbsError;
use topology::{BodyRecord, IdSource, MeasureError, StableId, TopologyError};

const BOX: &str = include_str!("../../../topology/examples/data/box.json");

fn load_box() -> Body {
    let record: BodyRecord = serde_json::from_str(BOX).unwrap();
    Body::from_record(&record, IdSource::new(), Tolerance::default()).unwrap()
}

/// The box, and a copy of it with numbers that follow its own.
fn operands() -> [Body; 2] {
    let ids = IdSource::new();
    [(), ()].map(|()| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&load_box()).unwrap();
        body
    })
}

fn mapped(failure: Failure) -> BooleanFault {
    let [first, second] = operands();
    public_fault(&failure, [&first, &second])
}

/// The first face of each operand, an edge of the first, and a number of
/// neither.
fn names() -> [EntityRef; 4] {
    let [first, second] = operands();
    let face = |body: &Body| {
        let (handle, _) = body.faces().iter().next().unwrap();
        EntityRef::face(body.faces().id(handle).unwrap())
    };
    let (edge, _) = first.edges().iter().next().unwrap();
    [
        face(&first),
        face(&second),
        EntityRef::edge(first.edges().id(edge).unwrap()),
        EntityRef::face(StableId::new(1_000_000).unwrap()),
    ]
}

fn unsolved(at: &[EntityRef]) -> BooleanFault {
    BooleanFault::Unsolved { at: at.to_vec() }
}

fn unrelated() -> BooleanFault {
    BooleanFault::InvalidOperand {
        cause: InvalidOperandCause::UnrelatedIdSources {},
    }
}

/// What a copy says of a number that a body of another source cannot take.
fn not_fresh() -> TopologyError {
    let error = load_box().copy_from(&load_box()).unwrap_err();
    assert!(matches!(error, TopologyError::IdNotFresh { .. }), "{error}");
    error
}

fn origin() -> Point3 {
    Point3::new(0.0, 0.0, 0.0)
}

#[test]
fn a_pair_of_surfaces_that_is_not_solved_is_unsupported() {
    let [a, b, ..] = names();
    let failure = Failure::NewArcs(NewArcError::UnsupportedPair {
        first: a,
        second: b,
        error: IntersectError::UnsupportedSurface,
    });
    let want = BooleanFault::UnsupportedPair {
        first: a,
        second: b,
    };
    assert_eq!(mapped(failure), want);
}

#[test]
fn an_edge_and_a_face_that_are_not_solved_are_unsupported() {
    let [_, b, edge, _] = names();
    for error in [
        IntersectError::UnsupportedCurve,
        IntersectError::UnsupportedSurface,
    ] {
        let failure = Failure::NewVertices(NewVertexError::UnsupportedPair {
            first: edge,
            second: b,
            error,
        });
        let want = BooleanFault::UnsupportedPair {
            first: edge,
            second: b,
        };
        assert_eq!(mapped(failure), want);
    }
}

#[test]
fn a_number_that_is_not_fresh_is_of_unrelated_sources_wherever_it_is() {
    let topology = not_fresh();
    let locate = LocateError::Topology(topology);
    let measure = MeasureError::Topology(topology);
    let [face, other, ..] = names();
    let not_placed = |error| {
        Failure::Choose(ChooseError::NotPlaced {
            face,
            at: origin(),
            error,
        })
    };
    let failures = [
        Failure::NewVertices(NewVertexError::Topology(topology)),
        Failure::NewVertices(NewVertexError::Locate(locate)),
        Failure::NewArcs(NewArcError::Topology(topology)),
        Failure::NewArcs(NewArcError::Locate(locate)),
        Failure::SplitEdges(SplitError::Topology(topology)),
        Failure::SplitEdges(SplitError::Locate(locate)),
        Failure::SplitFaces(SplitFaceError::Topology(topology)),
        Failure::SplitFaces(SplitFaceError::Locate(locate)),
        Failure::Choose(ChooseError::Groups(FaceGroupError::Locate(locate))),
        Failure::Choose(ChooseError::Operand(PointInSolidError::Locate(locate))),
        not_placed(PointInSolidError::Locate(locate)),
        Failure::Assemble(AssembleError::Locate(locate)),
        Failure::Assemble(AssembleError::SharedNewId { entity: other }),
        Failure::Assemble(AssembleError::History(ReportError::SharedOperandId {
            entity: other,
        })),
        Failure::Assemble(AssembleError::History(ReportError::NewEntityReusesId {
            entity: other,
        })),
        Failure::Undecided(measure),
    ];
    for failure in failures {
        let text = format!("{failure:?}");
        assert_eq!(mapped(failure), unrelated(), "{text}");
    }
}

#[test]
fn a_failure_that_names_nothing_is_unsolved_at_nothing() {
    let geometry = GeometryError::Overflow;
    let topology = TopologyError::StaleHandle;
    let locate = LocateError::NonFinitePoint;
    let body = load_box();
    let (shell, _) = body.shells().iter().next().unwrap();
    let invalid = GeometricError::Misfit(topology::Misfit {
        kind: topology::MisfitKind::VertexOffCurve,
        entity: topology::Entity::Shell(shell),
        distance: 0.5,
        parameter: 0.0,
    });
    let failures = [
        Failure::NewVertices(NewVertexError::Topology(topology)),
        Failure::NewVertices(NewVertexError::Geometry(geometry)),
        Failure::NewVertices(NewVertexError::Locate(locate)),
        Failure::NewVertices(NewVertexError::Intersect(IntersectError::UnsupportedCurve)),
        Failure::NewArcs(NewArcError::OddVertex { at: origin() }),
        Failure::NewArcs(NewArcError::Topology(topology)),
        Failure::NewArcs(NewArcError::Geometry(geometry)),
        Failure::NewArcs(NewArcError::Locate(locate)),
        Failure::SplitEdges(SplitError::Topology(topology)),
        Failure::SplitEdges(SplitError::Geometry(geometry)),
        Failure::SplitEdges(SplitError::Locate(locate)),
        Failure::SplitFaces(SplitFaceError::Topology(topology)),
        Failure::SplitFaces(SplitFaceError::Geometry(geometry)),
        Failure::SplitFaces(SplitFaceError::Locate(locate)),
        Failure::SplitFaces(SplitFaceError::Nurbs(NurbsError::InvalidDegree {
            degree: 0,
        })),
        Failure::Choose(ChooseError::Groups(FaceGroupError::Locate(locate))),
        Failure::Choose(ChooseError::Operand(PointInSolidError::NotASolid)),
        Failure::Choose(ChooseError::Operand(PointInSolidError::BudgetExceeded)),
        Failure::Assemble(AssembleError::Locate(locate)),
        Failure::Invalid(invalid),
        Failure::Undecided(MeasureError::NoVolume),
    ];
    for failure in failures {
        let text = format!("{failure:?}");
        assert_eq!(mapped(failure), unsolved(&[]), "{text}");
    }
}

#[test]
fn an_unsolved_failure_names_the_operand_entities_that_it_has() {
    let [a, b, edge, none] = names();
    let faces = [a, b];
    let at = origin();
    let split = |error| (Failure::SplitFaces(error), vec![a, b]);
    let one = |error| (Failure::SplitFaces(error), vec![a]);
    let cases = [
        (
            Failure::NewArcs(NewArcError::EndWithoutVertex {
                first: a,
                second: b,
                at,
            }),
            vec![a, b],
        ),
        (
            Failure::NewArcs(NewArcError::MidpointOnBoundary {
                first: a,
                second: b,
                at,
            }),
            vec![a, b],
        ),
        (
            Failure::SplitEdges(SplitError::OffEdge { edge: edge.id }),
            vec![edge],
        ),
        (
            Failure::SplitEdges(SplitError::SecondVertex { edge: edge.id }),
            vec![edge],
        ),
        (
            Failure::SplitEdges(SplitError::ThroughEnd { edge: edge.id }),
            vec![edge],
        ),
        split(SplitFaceError::UnsupportedCurve { faces }),
        split(SplitFaceError::OffPatch { faces, at }),
        one(SplitFaceError::FaceHasHoles { face: a }),
        one(SplitFaceError::NotOnBoundary { face: a }),
        split(SplitFaceError::ClosedAtCorner { faces, at }),
        split(SplitFaceError::NoCorner {
            faces,
            at,
            found: 0,
        }),
        split(SplitFaceError::EndsApart { faces }),
        split(SplitFaceError::LooseChain { faces }),
        split(SplitFaceError::SidesUnclear { faces }),
        (
            Failure::Choose(ChooseError::Groups(FaceGroupError::OneSided { face: a })),
            vec![a],
        ),
        (
            Failure::Choose(ChooseError::Groups(FaceGroupError::NoInsidePoint {
                faces: vec![b, none, a],
                found: 1,
            })),
            vec![b, a],
        ),
        (
            Failure::Choose(ChooseError::Operand(PointInSolidError::UnsupportedSurface(
                a,
            ))),
            vec![a],
        ),
        (
            Failure::Choose(ChooseError::NotPlaced {
                face: a,
                at,
                error: PointInSolidError::BudgetExceeded,
            }),
            vec![a],
        ),
        (
            Failure::Choose(ChooseError::OnOther { face: a, at, on: b }),
            vec![a, b],
        ),
        (
            Failure::Choose(ChooseError::Disagree { faces, at: [at; 2] }),
            vec![a, b],
        ),
        (
            Failure::Choose(ChooseError::SameSide {
                face: a,
                side: Side::Inside,
            }),
            vec![a],
        ),
        (
            Failure::Choose(ChooseError::Mislabelled {
                face: a,
                label: Side::OnSame,
                side: Side::Outside,
            }),
            vec![a],
        ),
        (
            Failure::Assemble(AssembleError::Unpaired { faces, kept: 1 }),
            vec![a, b],
        ),
        (
            Failure::Assemble(AssembleError::NoChoice { face: a }),
            vec![a],
        ),
        (Failure::Assemble(AssembleError::Torn { faces }), vec![a, b]),
        (
            Failure::Assemble(AssembleError::History(ReportError::NoFate { entity: a })),
            vec![a],
        ),
        // A piece that splitting made is of neither operand.
        (
            Failure::Assemble(AssembleError::Torn { faces: [a, none] }),
            vec![a],
        ),
    ];
    for (failure, want) in cases {
        let text = format!("{failure:?}");
        assert_eq!(mapped(failure), unsolved(&want), "{text}");
    }
}

#[test]
fn a_fault_that_a_step_holds_is_that_fault() {
    let fault = BooleanFault::BudgetExceeded {};
    let failures = [
        Failure::NewVertices(NewVertexError::Fault(fault.clone())),
        Failure::NewArcs(NewArcError::Fault(fault.clone())),
        Failure::SplitFaces(SplitFaceError::Fault(fault.clone())),
        Failure::Choose(ChooseError::Groups(FaceGroupError::Fault(fault.clone()))),
        Failure::Assemble(AssembleError::Fault(fault.clone())),
    ];
    for failure in failures {
        assert_eq!(mapped(failure), fault);
    }
}

#[test]
fn the_new_faults_have_their_messages() {
    let [a, b, ..] = names();
    let pair = BooleanFault::UnsupportedPair {
        first: a,
        second: b,
    };
    assert!(
        pair.to_string()
            .ends_with("meet in a way that is not solved")
    );
    let whole = "the kernel could not make a result that it can vouch for";
    assert_eq!(unsolved(&[]).to_string(), whole);
    assert!(
        unsolved(&[a])
            .to_string()
            .starts_with(&format!("{whole}, at "))
    );
    assert_eq!(
        unrelated().to_string(),
        "the operands take their IDs from unrelated sources, and the numbers clash"
    );
}
