//! Each operand of the corpus of hard cases (docs/plan.md P5-20) asked about
//! points of the other's faces, as the boolean will ask.

#[path = "../../../tests/hard_cases.rs"]
mod hard_cases;

use super::{is_on, p};
use crate::locate_solid::{PointInSolid, locate_in_solid};
use geometry::{Frame, Point3, RigidTransform, Vector3};
use hard_cases::{Case, Piece};
use numeric::Tolerance;
use test_bodies::membership::{Membership, Primitive};

/// Points of every face of a piece, some of them on its edges and corners.
fn points_of(piece: Piece) -> Vec<Point3> {
    let steps = [0.0, 0.25, 0.4375, 0.875, 1.0];
    let pairs = || steps.iter().flat_map(|&a| steps.map(|b| (a, b)));
    match piece {
        Piece::Block { size, at } => (0..3)
            .flat_map(|axis| [0.0, 1.0].map(|end| (axis, end)))
            .flat_map(|(axis, end)| {
                pairs().map(move |(a, b)| {
                    let mut share = [0.0; 3];
                    share[axis] = end;
                    share[(axis + 1) % 3] = a;
                    share[(axis + 2) % 3] = b;
                    let [x, y, z] = [0, 1, 2].map(|k| at[k] + share[k] * size[k]);
                    p(x, y, z)
                })
            })
            .collect(),
        Piece::Cylinder { radius, height, at } => pairs()
            .flat_map(|(a, b)| {
                let (sin, cos) = (a * std::f64::consts::TAU).sin_cos();
                [
                    (radius, b * height),
                    (b * radius, 0.0),
                    (b * radius, height),
                ]
                .map(|(reach, up)| p(at[0] + reach * cos, at[1] + reach * sin, at[2] + up))
            })
            .collect(),
    }
}

fn primitive(piece: Piece, placed: &RigidTransform, tolerance: Tolerance) -> Primitive {
    let (Piece::Block { at, .. } | Piece::Cylinder { at, .. }) = piece;
    let local = Frame::new(
        p(at[0], at[1], at[2]),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance,
    );
    let frame = placed.apply_frame(&local.unwrap()).unwrap();
    match piece {
        Piece::Block { size, .. } => Primitive::block(size, &frame, tolerance),
        Piece::Cylinder { radius, height, .. } => {
            Primitive::cylinder(radius, height, &frame, tolerance)
        }
    }
    .unwrap()
}

/// Asks `solid` about the points of `other`, and returns how many are inside,
/// outside and on it.
fn ask(case: &Case, solid: Piece, other: Piece, placed: Option<Frame>) -> [usize; 3] {
    let tolerance = Tolerance::new(case.tol, 1e-11).unwrap();
    let mut body = solid.build(case.tol);
    if let Some(frame) = placed {
        body = hard_cases::rotated(&body, frame, case.tol);
    }
    let moved = RigidTransform::new(placed.unwrap_or_else(super::world));
    let shape = primitive(solid, &moved, tolerance);
    // Where a placement rounds, a point at the tolerance can go either way.
    let slack = if placed.is_some() { 1e-9 } else { 0.0 };
    let mut counts = [0; 3];
    for point in points_of(other) {
        let point = moved.apply_point(point).unwrap();
        let bands = [case.tol.next_down() - slack, case.tol.next_down() + slack];
        let [expected, wider] = bands.map(|band| shape.classify(point, band).unwrap());
        let found = locate_in_solid(&body, point, tolerance)
            .unwrap_or_else(|e| panic!("{}, {point:?}: {e:?}", case.name));
        let (agrees, count) = match expected {
            Membership::Inside => (found == PointInSolid::Inside, 0),
            Membership::Outside => (found == PointInSolid::Outside, 1),
            Membership::InBand => (is_on(found), 2),
        };
        assert!(
            agrees || expected != wider,
            "{}, {point:?}: found {found:?}, not {expected:?}",
            case.name
        );
        counts[count] += 1;
    }
    counts
}

#[test]
fn the_faces_of_each_operand_are_told_apart_by_the_other() {
    let mut counts = [0; 3];
    for case in hard_cases::corpus() {
        for placed in hard_cases::placements(&case) {
            for (solid, other) in [(case.a, case.b), (case.b, case.a)] {
                let asked = ask(&case, solid, other, placed);
                (0..3).for_each(|k| counts[k] += asked[k]);
            }
        }
    }
    assert!(counts.iter().all(|&n| n > 1000), "{counts:?}");
}
