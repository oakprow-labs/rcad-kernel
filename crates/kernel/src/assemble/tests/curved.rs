//! A contact on a curved edge that the two bodies only touch at.

use super::*;
use crate::edge_contacts::{Lie, Place};
use crate::face_pairs::faces_by_id;
use crate::locate::locate_in_face;
use crate::{BooleanFault, PointInFace};
use geometry::{Circle, Curve};

/// The result would touch itself where both keep what is at the middle of a
/// contact, which on a curved edge is on the curve. Here the chord between the
/// ends is off the cube's top, and the arc's middle is on it.
#[test]
fn a_touched_rim_is_judged_in_the_middle_of_its_arc() {
    let base = Frame::new(
        Point3::new(9.0, 4.0, 8.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let cube = block([8.0; 3], &world(), tolerance()).unwrap().body;
    let drum = cylinder(2.0, 4.0, &base, tolerance()).unwrap().body;
    let [cube, drum] = on_one_source([&cube, &drum], 0);
    let top = faces_by_id(&cube)
        .into_iter()
        .find(|&face| {
            let at = Point3::new(4.0, 4.0, 8.0);
            locate_in_face(&cube, face, at, tolerance()).unwrap() == PointInFace::Inside
        })
        .unwrap();
    let rim = drum
        .edges()
        .iter()
        .find(|(_, edge)| {
            let curve = edge.curve();
            let start = curve.evaluate(curve.domain().start()).unwrap();
            curve.as_any().is::<Circle>() && start.z == 8.0
        })
        .unwrap()
        .0;
    let whole = |body: &Body| {
        let cut = split_edges(body, Operand::First, &[], tolerance()).unwrap();
        split_faces(&cut, Operand::First, &[], &[], tolerance()).unwrap()
    };
    let splits = [whole(&cube), whole(&drum)];
    let parts = [&splits[0], &splits[1]].map(|split| Part {
        pieces: Pieces::of(split).unwrap(),
        choices: faces_by_id(&split.body)
            .into_iter()
            .map(|face| (face, Choice::Keep))
            .collect(),
    });
    // The arc from (9, 6) through (7, 4) to (9, 2).
    let new = [[9.0, 6.0], [9.0, 2.0]].map(|[x, y]| NewVertex {
        position: Point3::new(x, y, 8.0),
        tolerance: None,
        old: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    });
    let contact = EdgeContact {
        ends: [0, 1],
        of: [Place::In(top), Place::On(rim)],
        crosses: false,
        sides: [[Lie::Outside; 2]; 2],
        on: [None; 4],
        range: Some([PI / 2.0, 1.5 * PI]),
        found: (
            1,
            drum.edges().id(rim).unwrap(),
            cube.faces().id(top).unwrap(),
        ),
    };
    let assembly = Assembly {
        operands: [&cube, &drum],
        splits: [&splits[0], &splits[1]],
        parts,
        new: &new,
        tolerance: tolerance(),
    };
    assert!(matches!(
        assembly.check_contacts(&[contact]),
        Err(AssembleError::Fault(BooleanFault::NonManifoldResult { .. }))
    ));
}
