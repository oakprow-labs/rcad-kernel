//! What the public boolean refuses, with which fault, and that every refusal
//! hands back both operands as they were.

use crate::boolean::{boxed, boxed_at, corner_boxes, drum, of_model, saved, upright};
use crate::extrude::{at, polygon, profile, rectangle, up};
use construct::{Profile, ProfileCurve};
use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, Line, Line2,
    ParameterRange, Point2, Point3, RigidTransform, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_kernel::{
    BooleanFault, BooleanOptions, EntityRef, InvalidOperandCause, Kind, Operand, Operation,
    boolean, extrude_sheet, extrude_solid, revolve_solid,
};
use std::any::Any;
use std::error::Error;
use std::f64::consts::PI;
use std::sync::Arc;
use test_bodies::block;
use topology::{Body, BodyRecord, Corner, EdgeGeometry, IdSource};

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
    rcad_kernel::Inventory::of(body)
        .iter()
        .any(|of| of == entity)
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

/// Flush with the side `x = 10` of a cube of side 10 from inside, and standing
/// on its top.
fn flush_and_stacked(ids: &IdSource) -> Body {
    let corners = [
        at(8.0, 6.0),
        at(10.0, 6.0),
        at(10.0, 12.0),
        at(6.0, 12.0),
        at(6.0, 10.0),
        at(8.0, 10.0),
    ];
    let outline = profile(polygon(&corners));
    let (t, ids) = (Tolerance::default(), ids.clone());
    let made = rcad_kernel::extrude_solid(&outline, up(2.0), t, ids).unwrap();
    made.body().duplicate()
}

// Faces that are on one another only within what an operand stores, not within
// the tolerance of the call: alone and beside faces that stand on one another.
// The docs promise a typed error and no more.
#[test]
fn flush_and_stacked_bodies_are_refused() {
    let t = Tolerance::default().linear();
    for mixed in [false, true] {
        let ids = IdSource::new();
        let a = boxed(&ids, [0.0; 3], [10.0; 3]);
        let mut b = if mixed {
            flush_and_stacked(&ids)
        } else {
            boxed(&ids, [8.0, 0.0, 0.0], [10.0, 8.0, 8.0])
        };
        let off = Frame::new(
            Point3::new(-2.0 * t, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            Tolerance::default(),
        );
        let off = RigidTransform::new(off.unwrap());
        b.transform(&off, Tolerance::default()).unwrap();
        let vertices: Vec<_> = b.vertices().iter().map(|(vertex, _)| vertex).collect();
        for vertex in vertices {
            b.set_vertex_tolerance(vertex, Some(3.0 * t)).unwrap();
        }
        let edges: Vec<_> = b.edges().iter().map(|(edge, _)| edge).collect();
        for edge in edges {
            b.set_edge_tolerance(edge, Some(3.0 * t)).unwrap();
        }
        for operation in [
            Operation::Union,
            Operation::Intersection,
            Operation::Subtraction,
        ] {
            refused(a.duplicate(), b.duplicate(), operation);
        }
    }
}

#[test]
fn flush_bodies_are_answered() {
    // A box of 2 by 8 by 8 inside, and a body of which 16 is inside and 16
    // stands on the top.
    for (mixed, union, less) in [(false, 1000.0, 872.0), (true, 1016.0, 984.0)] {
        let ids = IdSource::new();
        let a = boxed(&ids, [0.0; 3], [10.0; 3]);
        let b = if mixed {
            flush_and_stacked(&ids)
        } else {
            boxed(&ids, [8.0, 0.0, 0.0], [10.0, 8.0, 8.0])
        };
        for (operation, want) in [
            (Operation::Union, union),
            (Operation::Intersection, 1000.0 - less),
            (Operation::Subtraction, less),
        ] {
            let (a, b) = (a.duplicate(), b.duplicate());
            let made = boolean(a, b, operation, BooleanOptions::default()).unwrap();
            let options = topology::MeasureOptions::default();
            let found = made.body().volume(&options).unwrap().value();
            assert!((found - want).abs() < 1e-6, "{operation:?}: {found}");
        }
    }
}

/// A cube of side 8 and a box in its corner at (8, y, 8), whose faces there are
/// `x` and `z` tolerances outside those of the cube.
fn corner_flush([x, z]: [f64; 2]) -> [Body; 2] {
    let t = Tolerance::default().linear();
    let ids = IdSource::new();
    let cube = boxed(&ids, [0.0; 3], [8.0; 3]);
    let tool = boxed(&ids, [4.0, 2.0, 4.0], [8.0 + x * t, 6.0, 8.0 + z * t]);
    [cube, tool]
}

// Each plane is under the tolerance off, yet the two edges where they meet are
// one only if they are under it apart too: stepped in by 0.70 they are 0.99
// tolerances apart, and by 0.72 they are 1.02.
#[test]
fn flush_planes_whose_edges_are_a_tolerance_apart_are_refused() {
    let calls = [
        (Operation::Union, false, 512.0),
        (Operation::Union, true, 512.0),
        (Operation::Intersection, false, 64.0),
        (Operation::Intersection, true, 64.0),
        (Operation::Subtraction, false, 448.0),
        (Operation::Subtraction, true, 0.0),
    ];
    for step in [0.70, 0.72, 0.9] {
        for (operation, swap, want) in calls {
            let [mut a, mut b] = corner_flush([-step, -step]);
            if swap {
                std::mem::swap(&mut a, &mut b);
            }
            // The box less the cube is empty however far in it stops.
            if step > 0.71 && want > 0.0 {
                let fault = refused(a, b, operation);
                assert!(
                    matches!(fault, BooleanFault::Unsolved { .. }),
                    "{step} {operation:?}: {fault:?}"
                );
                continue;
            }
            let made = boolean(a, b, operation, BooleanOptions::default()).unwrap();
            if want == 0.0 {
                assert!(made.body().shells().is_empty(), "{step}");
                continue;
            }
            let options = topology::MeasureOptions::default();
            let found = made.body().volume(&options).unwrap().value();
            assert!((found - want).abs() < 1e-2, "{step} {operation:?}: {found}");
        }
    }
    // Where the box stands out on either plane it is refused from the vertices.
    for operation in [
        Operation::Union,
        Operation::Intersection,
        Operation::Subtraction,
    ] {
        let [a, b] = corner_flush([0.9, 0.9]);
        let fault = refused(a, b, operation);
        assert!(
            matches!(fault, BooleanFault::AmbiguousVertices { .. }),
            "{operation:?}: {fault:?}"
        );
        let [a, b] = corner_flush([-0.9, 0.9]);
        let fault = refused(a, b, operation);
        assert!(
            matches!(fault, BooleanFault::GuardBandViolation { .. }),
            "{operation:?}: {fault:?}"
        );
    }
}

// A box beside another, and a boss that stands on a face.
#[test]
fn stacked_bodies_are_joined() {
    for high in [[20.0, 10.0, 10.0], [18.0, 8.0, 8.0]] {
        let ids = IdSource::new();
        let a = boxed(&ids, [0.0; 3], [10.0; 3]);
        let b = boxed(&ids, [10.0, high[1] - 10.0, high[2] - 10.0], high);
        for operation in [Operation::Union, Operation::Subtraction] {
            let (a, b) = (a.duplicate(), b.duplicate());
            let made = boolean(a, b, operation, BooleanOptions::default()).unwrap();
            assert_eq!(made.body().shells().len(), 1, "{operation:?}");
        }
        let (a, b) = (a.duplicate(), b.duplicate());
        let both = boolean(a, b, Operation::Intersection, BooleanOptions::default()).unwrap();
        assert!(both.body().shells().is_empty());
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

// Two walls of parallel axes that touch along a line, level with each other and
// with their seams clear of it: the line ends on both rims at once, which is not
// solved yet.
#[test]
fn walls_that_touch_are_refused() {
    let ids = IdSource::new();
    let [a, b] = [(3.0, 0.0), (2.0, 5.0)].map(|(radius, x)| {
        let [z, aside] = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0]];
        drum(&ids, radius, 10.0, [x, 0.0, 0.0], z, aside)
    });
    let fault = refused(a, b, Operation::Union);
    assert!(
        matches!(fault, BooleanFault::TangentContact { .. }),
        "{fault:?}"
    );
}

// With the seam of the wider wall on the line, the seam stands for it: a union
// would meet itself there, the two share nothing, and each less the other is
// itself.
#[test]
fn walls_that_touch_along_a_seam_are_answered() {
    let solids = || {
        let ids = IdSource::new();
        let a = upright(&ids, 3.0, 10.0, [0.0; 3]);
        let b = upright(&ids, 2.0, 10.0, [5.0, 0.0, 3.0]);
        (a, b)
    };
    let (a, b) = solids();
    let fault = refused(a, b, Operation::Union);
    assert!(
        matches!(fault, BooleanFault::NonManifoldResult { .. }),
        "{fault:?}"
    );
    let left = |operation, swapped: bool| {
        let (a, b) = solids();
        let [a, b] = if swapped { [b, a] } else { [a, b] };
        let made = boolean(a, b, operation, BooleanOptions::default()).unwrap();
        volume(made.body())
    };
    let cases = [
        (Operation::Intersection, false, 0.0),
        (Operation::Subtraction, false, 90.0 * PI),
        (Operation::Subtraction, true, 40.0 * PI),
    ];
    for (operation, swapped, want) in cases {
        let found = left(operation, swapped);
        assert!((found - want).abs() < 1e-6, "{operation:?}: {found}");
    }
}

const T: f64 = 1.0 / 1024.0;

/// The part of a cylinder about the vertical through `axis` between two angles
/// and two heights, closed by two flat sides that meet in the axis.
fn sector(
    ids: &IdSource,
    axis: [f64; 2],
    radius: f64,
    [from, to]: [f64; 2],
    [low, high]: [f64; 2],
) -> Body {
    let tolerance = Tolerance::new(T, 1e-11).unwrap();
    let centre = Point3::new(axis[0], axis[1], low);
    let east = Vector3::new(1.0, 0.0, 0.0);
    let place = Frame::new(centre, up(1.0), east, tolerance).unwrap();
    let turn = ParameterRange::new(from, to).unwrap();
    let arc = Circle::new(place, radius, turn, tolerance).unwrap();
    let [start, end] = [from, to].map(|angle| arc.evaluate(angle).unwrap());
    let side = |from, to| ProfileCurve::Line(Line::between(from, to, tolerance).unwrap());
    let curves = vec![
        side(centre, start),
        ProfileCurve::Circle(arc),
        side(end, centre),
    ];
    let outline = Profile::new(curves, Vec::new(), tolerance.angular(), tolerance).unwrap();
    let made = extrude_solid(&outline, up(high - low), tolerance, IdSource::new()).unwrap();
    of_model(ids, made.body())
}

/// Every boolean of the two, in both orders, names an edge of one on a face of
/// the other.
#[track_caller]
fn assert_edge_on_face(a: &Body, b: &Body) {
    let options = BooleanOptions::default().with_tolerance(Tolerance::new(T, 1e-11).unwrap());
    for (first, second) in [(a, b), (b, a)] {
        for operation in [
            Operation::Union,
            Operation::Intersection,
            Operation::Subtraction,
        ] {
            let (first, second) = (first.duplicate(), second.duplicate());
            let (fault, _) = refused_with(first, second, operation, options.clone());
            assert!(
                matches!(fault, BooleanFault::EdgeOnFace { .. }),
                "{operation:?}: {fault:?}"
            );
        }
    }
}

// The axes are 1.01 T apart, and the walls at most 0.3 T over the angles that
// both have.
#[test]
fn walls_that_are_near_only_where_both_are_name_an_edge_on_a_face() {
    let ids = IdSource::new();
    let (sin, cos) = 2.3_f64.sin_cos();
    let off = 1.01 * T;
    let one = sector(&ids, [0.0; 2], 20.0, [0.0, 1.0], [0.0, 3.0]);
    let other = sector(&ids, [off * cos, off * sin], 20.0, [0.7, 3.7], [1.0, 2.0]);
    assert_edge_on_face(&one, &other);
}

// The radii are 0.9 T apart and the axes 0.6 T, and the walls at most 0.9 T.
#[test]
fn a_part_of_a_plug_that_is_near_the_wall_of_its_hole_names_an_edge_on_a_face() {
    let tolerance = Tolerance::new(T, 1e-11).unwrap();
    let ids = IdSource::new();
    let plate = boxed_at(&ids, [-4.0, -4.0, 0.0], [4.0, 4.0, 3.0], tolerance);
    let drill = upright(&ids, 2.0, 5.0, [0.0, 0.0, -1.0]);
    let options = BooleanOptions::default().with_tolerance(tolerance);
    let holed = boolean(plate, drill, Operation::Subtraction, options).unwrap();
    let plug = sector(
        &ids,
        [0.6 * T, 0.0],
        2.0 - 0.9 * T,
        [0.05, 1.55],
        [-1.0, 4.0],
    );
    assert_edge_on_face(&holed.into_body(), &plug);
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

/// A line as a curve type of the caller's own, which no step knows.
struct OwnLine(Arc<dyn Curve + Send + Sync>);

impl Curve for OwnLine {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.0.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }

    fn restricted(
        &self,
        range: ParameterRange,
        tol: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self(self.0.restricted(range, tol)?)))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(
        &self,
        transform: &RigidTransform,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self(self.0.moved(transform)?)))
    }
}

/// A box of side 4 whose top face is split by a diagonal on an [`OwnLine`],
/// and the diagonal. Such a body passes both checks and has no record.
fn box_with_an_own_diagonal(ids: &IdSource) -> (Body, EntityRef) {
    let t = Tolerance::default();
    let mut body = boxed(ids, [0.0; 3], [4.0; 3]);
    let ends = [Point3::new(0.0, 0.0, 4.0), Point3::new(4.0, 4.0, 4.0)];
    let position = |body: &Body, halfedge| {
        let origin = body.halfedges().get(halfedge).unwrap().origin();
        body.vertices().get(origin).unwrap().position()
    };
    let top: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(handle, _)| handle)
        .filter(|&h| {
            let next = body.halfedges().get(h).unwrap().next();
            let after = body.halfedges().get(next).unwrap().next();
            [h, next, after]
                .iter()
                .all(|&h| (position(&body, h).z - 4.0).abs() < 1e-9)
        })
        .collect();
    let corner = |end: Point3| {
        let found = top
            .iter()
            .find(|&&h| (position(&body, h) - end).length() < 1e-9);
        *found.unwrap()
    };
    let [from, to] = ends.map(corner);
    let bound = body.halfedges().get(from).unwrap().parent_loop().unwrap();
    let face = body.loops().get(bound).unwrap().face();
    let surface = body.faces().get(face).unwrap().surface();
    let origin = surface.evaluate(0.0, 0.0).unwrap();
    let u = surface.evaluate(1.0, 0.0).unwrap() - origin;
    let v = surface.evaluate(0.0, 1.0).unwrap() - origin;
    let [a, b] = ends.map(|p| Point2::new((p - origin).dot(u), (p - origin).dot(v)));
    let line = Line::between(ends[0], ends[1], t).unwrap();
    let length = (ends[1] - ends[0]).length();
    let along = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
    let pcurve = Arc::new(Line2::new(a, along, line.domain()).unwrap());
    let geometry = EdgeGeometry {
        curve: Arc::new(OwnLine(Arc::new(line))),
        along: pcurve.clone(),
        against: pcurve,
    };
    let made = body
        .make_edge_face(Corner::Before(from), Corner::Before(to), geometry, None)
        .unwrap();
    let edge = body.halfedges().get(made).unwrap().edge();
    let id = body.edges().id(edge).unwrap();
    let named = rcad_kernel::Inventory::of(&body)
        .iter()
        .find(|of| of.kind == Kind::Edge && of.id == id)
        .unwrap();
    body.validate(t).unwrap();
    body.validate_geometry(t).unwrap();
    (body, named)
}

/// What a body with no record is made of, down to which curve and surface
/// each edge and face holds.
fn held(body: &Body) -> String {
    let entities: Vec<_> = rcad_kernel::Inventory::of(body).iter().collect();
    let vertices: Vec<_> = body
        .vertices()
        .iter()
        .map(|(h, vertex)| (h, vertex.position(), vertex.tolerance()))
        .collect();
    let halfedges: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, half)| (h, half.origin(), half.next(), half.edge()))
        .collect();
    let edges: Vec<_> = body
        .edges()
        .iter()
        .map(|(h, edge)| (h, std::ptr::from_ref(edge.curve()).cast::<()>()))
        .collect();
    let faces: Vec<_> = body
        .faces()
        .iter()
        .map(|(h, face)| (h, std::ptr::from_ref(face.surface()).cast::<()>()))
        .collect();
    format!("{entities:?} {vertices:?} {halfedges:?} {edges:?} {faces:?}")
}

#[test]
fn an_edge_on_a_callers_own_curve_and_the_face_it_meets_are_named() {
    let ids = IdSource::new();
    let (own, diagonal) = box_with_an_own_diagonal(&ids);
    let other = boxed(&ids, [1.0, 1.5, 3.0], [2.5, 3.5, 6.0]);
    let operands = [own.duplicate(), other.duplicate()];
    let before = operands.each_ref().map(held);

    let Err(error) = boolean(own, other, Operation::Union, BooleanOptions::default()) else {
        panic!("a result");
    };
    let BooleanFault::UnsupportedPair { first, second, .. } = *error.fault() else {
        panic!("{:?}", error.fault());
    };
    assert_eq!(first, diagonal);
    assert_eq!(second.kind, Kind::Face);
    assert!(has(&operands[1], second));
    assert!(error.source().is_some());
    let (own, other) = error.into_operands();
    assert_eq!([held(&own), held(&other)], before);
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

/// A drum of radius 2 on the z axis from 0 to 6, with a hole of radius 0.5
/// drilled across it at the height 2.
fn drilled_across(ids: &IdSource) -> Body {
    let whole = upright(ids, 2.0, 6.0, [0.0; 3]);
    let across = [0.0, 1.0, 0.0];
    let drill = drum(ids, 0.5, 6.0, [0.0, -3.0, 2.0], across, [0.0, 0.0, 1.0]);
    let made = boolean(
        whole,
        drill,
        Operation::Subtraction,
        BooleanOptions::default(),
    );
    made.unwrap().into_body()
}

#[test]
fn a_hole_drilled_across_the_shared_wall_names_an_edge_on_a_face() {
    let ids = IdSource::new();
    let other = upright(&ids, 2.0, 4.0, [0.0, 0.0, 1.0]);
    assert_edge_on_face(&drilled_across(&ids), &other);
}

fn volume(body: &Body) -> f64 {
    let options = topology::MeasureOptions::default();
    body.volume(&options).unwrap().value()
}

/// What two cylinders that cross at right angles, on axes that meet, have in
/// common, the narrow one going right through: the integral over `x` of
/// `4 sqrt(wide^2 - x^2) sqrt(narrow^2 - x^2)`, taken at `x = narrow sin a`
/// by the midpoint rule.
fn crossing_volume(wide: f64, narrow: f64) -> f64 {
    let steps = 64;
    let step = PI / f64::from(steps);
    let sum: f64 = (0..steps)
        .map(|i| {
            let (sin, cos) = (-PI / 2.0 + (f64::from(i) + 0.5) * step).sin_cos();
            (wide * wide - (narrow * sin).powi(2)).sqrt() * cos * cos
        })
        .sum();
    4.0 * narrow * narrow * sum * step
}

// The two share a plain drum of height 2, above the hole.
#[test]
fn a_hole_drilled_across_outside_the_shared_wall_is_answered() {
    let ids = IdSource::new();
    let drilled = drilled_across(&ids);
    let other = upright(&ids, 2.0, 4.0, [0.0, 0.0, 4.0]);
    let [shared, own] = [8.0 * PI, 24.0 * PI - crossing_volume(2.0, 0.5)];
    for (first, second, operation, want) in [
        (&drilled, &other, Operation::Union, own + shared),
        (&other, &drilled, Operation::Union, own + shared),
        (&drilled, &other, Operation::Intersection, shared),
        (&drilled, &other, Operation::Subtraction, own - shared),
        (&other, &drilled, Operation::Subtraction, shared),
    ] {
        let (first, second) = (first.duplicate(), second.duplicate());
        let made = boolean(first, second, operation, BooleanOptions::default()).unwrap();
        assert_eq!(made.body().shells().len(), 1, "{operation:?}");
        let found = volume(made.body());
        assert!(
            (found - want).abs() < 1e-3,
            "{operation:?}: {found} not {want}"
        );
    }
}

/// A drum of radius 2 from 0 up to the plane `z = 2 + x / 4`.
fn cut_at_a_lean(ids: &IdSource) -> Body {
    let t = Tolerance::default();
    let origin = Point3::new(0.0, 0.0, 2.0);
    let normal = Vector3::new(-0.25, 0.0, 1.0);
    let along = Vector3::new(1.0, 0.0, 0.25);
    let place = Frame::new(origin, normal, along, t).unwrap();
    let corner = origin - place.x_axis() * 8.0 - place.y_axis() * 8.0;
    let corner = Frame::new(corner, normal, along, t).unwrap();
    let tool = block([16.0, 16.0, 8.0], &corner, t).unwrap();
    let whole = upright(ids, 2.0, 4.0, [0.0; 3]);
    let options = BooleanOptions::default();
    let made = boolean(
        whole,
        of_model(ids, &tool.body),
        Operation::Subtraction,
        options,
    );
    made.unwrap().into_body()
}

#[test]
fn a_drum_cut_at_a_lean_inside_an_equal_drum_names_an_edge_on_a_face() {
    let ids = IdSource::new();
    let cut = cut_at_a_lean(&ids);
    assert!((volume(&cut) - 8.0 * PI).abs() < 1e-3);
    assert_edge_on_face(&cut, &upright(&ids, 2.0, 3.0, [0.0, 0.0, 1.0]));
}

/// A slot of width 4 from `x = -2` to 6, 3 high, its round ends of radius 2
/// about `x = 0` and `x = 4`.
fn slot(ids: &IdSource) -> Body {
    let t = Tolerance::default();
    let end = |x: f64, from: f64| {
        let place = Frame::new(
            Point3::new(x, 0.0, 0.0),
            up(1.0),
            Vector3::new(1.0, 0.0, 0.0),
            t,
        );
        let turn = ParameterRange::new(from, from + PI).unwrap();
        Circle::new(place.unwrap(), 2.0, turn, t).unwrap()
    };
    let (right, left) = (end(4.0, -PI / 2.0), end(0.0, PI / 2.0));
    let at_end = |arc: &Circle, angle: f64| arc.evaluate(angle).unwrap();
    let side = |from, to| ProfileCurve::Line(Line::between(from, to, t).unwrap());
    let curves = vec![
        side(at_end(&left, 1.5 * PI), at_end(&right, -PI / 2.0)),
        ProfileCurve::Circle(right),
        side(at_end(&right, PI / 2.0), at_end(&left, PI / 2.0)),
        ProfileCurve::Circle(left),
    ];
    let outline = Profile::new(curves, Vec::new(), t.angular(), t).unwrap();
    let made = extrude_solid(&outline, up(3.0), t, ids.clone()).unwrap();
    made.body().duplicate()
}

// The flat sides of the slot run into the cylinder of the drum along a line.
#[test]
fn a_drum_in_the_round_end_of_a_slot_is_a_tangent_contact() {
    let ids = IdSource::new();
    let slot = slot(&ids);
    let pin = upright(&ids, 2.0, 3.0, [4.0, 0.0, 1.0]);
    for (first, second) in [(&slot, &pin), (&pin, &slot)] {
        for operation in [
            Operation::Union,
            Operation::Intersection,
            Operation::Subtraction,
        ] {
            let fault = refused(first.duplicate(), second.duplicate(), operation);
            assert!(
                matches!(fault, BooleanFault::TangentContact { .. }),
                "{operation:?}: {fault:?}"
            );
        }
    }
}

// The seam of the upper drum is turned by 1 radian. With the seams in line the
// fault is another (docs/enhancements.md).
#[test]
fn stacked_drums_with_axes_apart_by_over_the_tolerance_name_an_edge_on_a_face() {
    let ids = IdSource::new();
    let lower = upright(&ids, 2.0, 3.0, [0.0; 3]);
    let (sin, cos) = 1.0_f64.sin_cos();
    for foot in [[1.5 * T, 0.0, 3.0], [0.0, 1.5 * T, 3.0]] {
        let axis = [0.0, 0.0, 1.0];
        let upper = drum(&ids, 2.0, 2.0, foot, axis, [cos, sin, 0.0]);
        assert_edge_on_face(&lower, &upper);
    }
}
