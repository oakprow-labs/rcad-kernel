//! Faces split along open chains (docs/plan.md P5-25).
//!
//! The areas of the pieces are written down by hand, and add up to the face's.
//! The tolerance is `2^-10` mm.

use super::*;
use crate::arc_edges::arc_edges;
use crate::locate::parameter_on;
use crate::new_arcs::new_arcs;
use crate::new_vertices::{EdgeAt, new_vertices};
use crate::split_edges::split_edges;
use crate::{PointInFace, locate_in_face};
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Curve, Frame, Line, ParameterRange, Plane, Vector3, closed_form_pcurve};
use nurbs::{KnotVector, NurbsCurve};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::placements::Placements;
use test_bodies::{block, cylinder};
use topology::{IdSource, MeasureOptions};

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn v([x, y, z]: [f64; 3]) -> Vector3 {
    Vector3::new(x, y, z)
}

fn world() -> Frame {
    Frame::new(
        p([0.0; 3]),
        v([0.0, 0.0, 1.0]),
        v([1.0, 0.0, 0.0]),
        tolerance(),
    )
    .unwrap()
}

/// A frame given in the axes of `to`.
fn frame(to: &Frame, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let turned = |[x, y, z]: [f64; 3]| to.x_axis() * x + to.y_axis() * y + to.z_axis() * z;
    Frame::new(
        to.origin() + turned(origin),
        turned(z),
        turned(x),
        tolerance(),
    )
    .unwrap()
}

fn boxed(to: &Frame, low: [f64; 3], high: [f64; 3]) -> Body {
    let size = [0, 1, 2].map(|k| high[k] - low[k]);
    let place = frame(to, low, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    block(size, &place, tolerance()).unwrap().body
}

/// A drum of radius 2 about an upright axis, from `origin`, with its seam
/// `seam` radians round from x.
fn drum(to: &Frame, origin: [f64; 3], height: f64, seam: f64) -> Body {
    let (sin, cos) = seam.sin_cos();
    let place = frame(to, origin, [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    cylinder(2.0, height, &place, tolerance()).unwrap().body
}

/// Two operands on one ID source, taken as far as the arcs.
struct Case {
    bodies: [Body; 2],
    vertices: Vec<NewVertex>,
    cut: [SplitEdges; 2],
    edges: Vec<ArcEdge>,
}

const SIDES: [Operand; 2] = [Operand::First, Operand::Second];

impl Case {
    fn new(a: &Body, b: &Body) -> Self {
        let ids = IdSource::new();
        let bodies = [a, b].map(|from| {
            let mut body = Body::new(ids.clone());
            body.copy_from_with_new_ids(from).unwrap();
            body
        });
        let [first, second] = &bodies;
        let vertices = new_vertices(first, second, tolerance()).unwrap();
        let arcs = new_arcs(first, second, (&vertices, &[]), tolerance()).unwrap();
        let edges = arc_edges(first, second, &arcs, tolerance()).unwrap();
        let cut =
            [0, 1].map(|i| split_edges(&bodies[i], SIDES[i], &vertices, tolerance()).unwrap());
        Self {
            bodies,
            vertices,
            cut,
            edges,
        }
    }

    fn split(&self, side: usize) -> Result<SplitFaces, SplitFaceError> {
        split_faces(
            &self.cut[side],
            SIDES[side],
            &self.edges,
            &self.vertices,
            tolerance(),
        )
    }
}

fn record(body: &Body) -> String {
    let mut record = serde_json::to_value(body.record().unwrap()).unwrap();
    record.as_object_mut().unwrap().remove("last_id").unwrap();
    record.to_string()
}

fn area(body: &Body, face: Handle<Face>) -> f64 {
    body.face_area(face, &MeasureOptions::default())
        .unwrap()
        .value()
}

/// The areas of the pieces of each face that was split, both in order.
/// Checks what holds for every split: the body passes its own checks, the
/// pieces of a face add up to it, they have new IDs and name it as their
/// parent, and all else keeps its ID.
fn pieces(before: &Body, after: &SplitFaces, arcs: usize) -> Vec<Vec<f64>> {
    let body = &after.body;
    assert_eq!(body.validate(tolerance()), Ok(()));
    let mut upright = body.duplicate();
    if before.volume(&MeasureOptions::default()).unwrap().value() < 0.0 {
        upright.invert().unwrap();
    }
    assert_eq!(upright.validate_geometry(tolerance()), Ok(()));
    assert_eq!(after.arcs.len(), arcs);
    // No edge but the arcs is left, and none is lost.
    assert_eq!(body.edges().len(), before.edges().len() + arcs);
    for (edge, _) in before.edges().iter() {
        assert!(body.edges().get(edge).is_ok());
    }
    for (vertex, _) in before.vertices().iter() {
        assert!(body.vertices().get(vertex).is_ok());
    }
    let mut found: Vec<Vec<f64>> = Vec::new();
    let mut faces = 0;
    for (old, _) in before.faces().iter() {
        let id = before.faces().id(old).unwrap();
        let mut areas: Vec<f64> = body
            .faces()
            .iter()
            .filter(|&(face, _)| body.parents(Entity::Face(face)).unwrap() == [id])
            .map(|(face, _)| {
                assert!(body.faces().id(face).unwrap() > id);
                area(body, face)
            })
            .collect();
        if areas.is_empty() {
            assert!(body.faces().handle(id).is_ok());
            faces += 1;
            continue;
        }
        assert!(body.faces().handle(id).is_err());
        faces += areas.len();
        assert!((areas.iter().sum::<f64>() - area(before, old)).abs() < 1e-6);
        areas.sort_by(f64::total_cmp);
        found.push(areas);
    }
    assert_eq!(faces, body.faces().len());
    found.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a.len().cmp(&b.len())));
    found
}

fn assert_areas(found: &[Vec<f64>], want: &[&[f64]]) {
    assert_areas_within(found, want, 1e-6);
}

fn assert_areas_within(found: &[Vec<f64>], want: &[&[f64]], off: f64) {
    let near = |a: &[f64], b: &[f64]| {
        a.len() == b.len() && a.iter().zip(b).all(|(a, b)| (a - b).abs() < off)
    };
    let same = found.len() == want.len() && found.iter().zip(want).all(|(a, b)| near(a, b));
    assert!(same, "{found:?} {want:?}");
}

/// Splits one operand and compares the areas of the pieces.
fn assert_split(case: &Case, side: usize, want: &[&[f64]]) -> SplitFaces {
    let (after, found) = split_and_measure(case, side);
    assert_areas(&found, want);
    after
}

fn split_and_measure(case: &Case, side: usize) -> (SplitFaces, Vec<Vec<f64>>) {
    let before = record(&case.cut[side].body);
    let after = case.split(side).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(record(&case.cut[side].body), before);
    for (edge, &halfedge) in case.edges.iter().zip(&after.arcs) {
        let made = after.body.halfedges().get(halfedge).unwrap().edge();
        let made = after.body.edges().get(made).unwrap();
        assert_eq!(made.halfedge(), halfedge);
        assert_eq!(made.curve().domain(), edge.curve.domain());
    }
    let found = pieces(&case.cut[side].body, &after, case.edges.len());
    (after, found)
}

/// The world, and places turned and moved at random.
fn places() -> Vec<Frame> {
    let mut places = Placements::new(29, 50.0, tolerance()).unwrap();
    let turned = (0..3).map(|_| places.general());
    [world()].into_iter().chain(turned).collect()
}

#[test]
fn two_boxes_that_cross_at_a_corner_have_three_faces_cut_in_an_angle() {
    for to in places() {
        let case = Case::new(
            &boxed(&to, [0.0; 3], [8.0; 3]),
            &boxed(&to, [5.0, 4.0, 6.0], [13.0; 3]),
        );
        let first: [&[f64]; 3] = [&[6.0, 58.0], &[8.0, 56.0], &[12.0, 52.0]];
        let after = assert_split(&case, 0, &first);
        // Three vertices are where edges were cut, and three inside faces.
        assert!(after.vertices.iter().all(Option::is_some));
        assert_eq!(after.vertices.len(), 6);
        let second: [&[f64]; 3] = [&[6.0, 50.0], &[8.0, 55.0], &[12.0, 60.0]];
        assert_split(&case, 1, &second);
    }
}

#[test]
fn a_slab_across_a_box_cuts_four_faces_in_three() {
    for to in places() {
        let case = Case::new(
            &boxed(&to, [0.0; 3], [8.0; 3]),
            &boxed(&to, [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0]),
        );
        assert_split(&case, 0, &[&[16.0, 24.0, 24.0][..]; 4]);
    }
}

// `pieces` asks for parents that are the split face's ID alone.
#[test]
fn a_piece_of_a_face_with_parents_names_only_that_face() {
    let mut case = Case::new(
        &boxed(&world(), [0.0; 3], [8.0; 3]),
        &boxed(&world(), [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0]),
    );
    let body = &mut case.cut[0].body;
    let faces: Vec<_> = body.faces().iter().map(|(face, _)| face).collect();
    for face in faces {
        let older = StableId::new(900_000).unwrap();
        body.set_parents(Entity::Face(face), &[older]).unwrap();
    }
    assert_split(&case, 0, &[&[16.0, 24.0, 24.0][..]; 4]);
}

#[test]
fn a_cylinder_is_cut_across_from_seam_to_seam() {
    for to in places().into_iter().take(2) {
        for seam in [0.0, 1.0, 4.0] {
            let case = Case::new(
                &drum(&to, [0.0; 3], 8.0, seam),
                &boxed(&to, [-4.0, -4.0, 3.0], [4.0, 4.0, 12.0]),
            );
            assert_split(&case, 0, &[&[12.0 * PI, 20.0 * PI]]);
        }
    }
}

// The plane leans by an angle whose cosine is 0.96. Its ellipse is a fitted
// p-curve on the side, and starts away from the seam for most of these seams.
#[test]
fn a_cylinder_is_cut_across_at_a_lean() {
    for (to, seams) in places()
        .iter()
        .zip([&[0.0, 1.0, FRAC_PI_2, 4.0][..], &[2.0]])
    {
        for &seam in seams {
            let place = frame(to, [0.0, 0.0, 3.0], [0.28, 0.0, 0.96], [0.96, 0.0, -0.28]);
            let case = Case::new(
                &drum(to, [0.0; 3], 8.0, seam),
                &boxed(&place, [-9.0, -9.0, 0.0], [9.0, 9.0, 12.0]),
            );
            // The fit may be off by the tolerance all the way round.
            let (_, found) = split_and_measure(&case, 0);
            assert_areas_within(&found, &[&[12.0 * PI, 20.0 * PI]], 4.0 * PI * T);
        }
    }
}

// The plane is at half the radius: a third of a turn is beyond it.
#[test]
fn a_cylinder_is_cut_along_and_so_are_its_caps() {
    let cap = 4.0 * PI / 3.0 - 3.0_f64.sqrt();
    let caps: &[f64] = &[cap, 4.0 * PI - cap];
    let (third, rest) = (32.0 * PI / 3.0, 64.0 * PI / 3.0);
    for to in places() {
        // Off the part beyond the plane, on it, and off its middle.
        for (seam, side) in [
            (PI, vec![0.5 * rest, 0.5 * rest, third]),
            (0.0, vec![0.5 * third, 0.5 * third, rest]),
            (
                0.5,
                vec![(PI / 3.0 - 0.5) * 16.0, (PI / 3.0 + 0.5) * 16.0, rest],
            ),
        ] {
            let case = Case::new(
                &drum(&to, [0.0; 3], 8.0, seam),
                &boxed(&to, [1.0, -4.0, -1.0], [9.0, 4.0, 9.0]),
            );
            assert_split(&case, 0, &[caps, caps, &side]);
        }
    }
}

#[test]
fn a_drum_half_in_a_box_splits_both() {
    for to in places().into_iter().take(2) {
        let case = Case::new(
            &boxed(&to, [0.0; 3], [8.0; 3]),
            &drum(&to, [8.0, 4.0, -2.0], 12.0, PI),
        );
        let end: &[f64] = &[TAU, 64.0 - TAU];
        assert_split(&case, 0, &[end, end, &[16.0, 16.0, 32.0]]);
        let side: &[f64] = &[8.0 * PI, 8.0 * PI, 32.0 * PI];
        assert_split(&case, 1, &[side]);
    }
}

/// A plate of 8 by 8 by 2 with a round hole of radius 2 in its middle, whose
/// wall has its normal into the solid.
fn holed() -> Body {
    let c = [[0.0, 0.0], [8.0, 0.0], [8.0, 8.0], [0.0, 8.0]].map(|[x, y]| p([x, y, 0.0]));
    let outline = (0..4)
        .map(|i| Line::between(c[i], c[(i + 1) % 4], tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let round = frame(&world(), [4.0, 4.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let round = Circle::new(round, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let holes = vec![vec![ProfileCurve::Circle(round)]];
    let profile = Profile::new(outline, holes, tolerance().angular(), tolerance()).unwrap();
    let up = v([0.0, 0.0, 2.0]);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    made.body().duplicate()
}

/// Stores this tolerance on every edge round a hole.
fn loosen_rims(body: &mut Body, stored: f64) {
    let halfedges = body.halfedges().iter();
    let edges: Vec<_> = halfedges
        .filter(|(_, halfedge)| {
            let bound = halfedge.parent_loop().unwrap();
            let face = body.loops().get(bound).unwrap().face();
            body.faces().get(face).unwrap().outer_loop() != bound
        })
        .map(|(_, halfedge)| halfedge.edge())
        .collect();
    assert!(!edges.is_empty());
    for edge in edges {
        body.set_edge_tolerance(edge, Some(stored)).unwrap();
    }
}

#[test]
fn a_face_with_holes_is_refused_and_the_wall_of_one_is_split() {
    // This plane misses the hole, so no chain joins it to the outer loop, and
    // by less than its rim stores, so nothing tells which side it is on.
    let near = boxed(&world(), [6.0 + 2.0 * T, -1.0, -1.0], [9.0; 3]);
    let mut case = Case::new(&holed(), &near);
    loosen_rims(&mut case.cut[0].body, 3.0 * T);
    let before = record(&case.cut[0].body);
    let refused = case.split(0).map(|_| ()).unwrap_err();
    let SplitFaceError::FaceHasHoles { face } = refused else {
        panic!("{refused:?}");
    };
    let id = |face| EntityRef::face(case.bodies[0].faces().id(face).unwrap());
    let caps: Vec<_> = case.bodies[0]
        .faces()
        .iter()
        .filter(|(_, f)| !f.inner_loops().is_empty())
        .map(|(h, _)| id(h))
        .collect();
    assert!(caps.contains(&face));
    assert_eq!(record(&case.cut[0].body), before);

    // The wall alone. Its seam is at x = 6, and the plane at half the radius.
    let mut case = Case::new(&holed(), &boxed(&world(), [-1.0, 3.0, -1.0], [9.0; 3]));
    let walls: Vec<_> = case.bodies[0]
        .faces()
        .iter()
        .filter(|(_, f)| f.surface().as_any().is::<geometry::Cylinder>())
        .map(|(h, f)| (h, f.same_sense()))
        .collect();
    assert!(walls.iter().all(|&(_, same_sense)| !same_sense));
    case.edges
        .retain(|arc| walls.iter().any(|&(wall, _)| wall == arc.faces[0]));
    assert!(!case.edges.is_empty());
    let after = case.split(0).unwrap();
    let found = pieces(&case.cut[0].body, &after, case.edges.len());
    assert_areas(
        &found,
        &[&[2.0 * PI / 3.0, 8.0 * PI / 3.0, 14.0 * PI / 3.0]],
    );
}

#[test]
fn an_operand_turned_inside_out_is_split_as_it_was() {
    let other = drum(&world(), [8.0, 4.0, -2.0], 12.0, PI);
    let mut case = Case::new(&boxed(&world(), [0.0; 3], [8.0; 3]), &other);
    for cut in &mut case.cut {
        cut.body.invert().unwrap();
    }
    let end: &[f64] = &[TAU, 64.0 - TAU];
    assert_split(&case, 0, &[end, end, &[16.0, 16.0, 32.0]]);
    assert_split(&case, 1, &[&[8.0 * PI, 8.0 * PI, 32.0 * PI]]);
}

/// Curves drawn by hand on the top face, `z = 8`, of a cube from the origin.
struct Drawn {
    cut: SplitEdges,
    vertices: Vec<NewVertex>,
    edges: Vec<ArcEdge>,
    tolerance: Tolerance,
}

/// A curve on `z = 8`, and the places of its ends in the list of vertices.
type Stroke = (Arc<dyn Curve + Send + Sync>, [usize; 2]);

fn straight(at: &[[f64; 2]], pairs: &[[usize; 2]]) -> Vec<Stroke> {
    let line = |&[a, b]: &[usize; 2]| -> Stroke {
        let [a3, b3] = [a, b].map(|i| p([at[i][0], at[i][1], 8.0]));
        (
            Arc::new(Line::between(a3, b3, tolerance()).unwrap()),
            [a, b],
        )
    };
    pairs.iter().map(line).collect()
}

impl Drawn {
    fn new(at: &[[f64; 2]], strokes: Vec<Stroke>) -> Self {
        let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
        Self::on(&cube, [4.0, 4.0], at, strokes)
    }

    /// On the face of `body` that has the point `[x, y]` of `z = 8` inside.
    fn on(body: &Body, [x, y]: [f64; 2], at: &[[f64; 2]], strokes: Vec<Stroke>) -> Self {
        let body = {
            let mut copy = Body::new(IdSource::new());
            copy.copy_from_with_new_ids(body).unwrap();
            copy
        };
        let is_top = |face: &Handle<Face>| {
            let place = locate_in_face(&body, *face, p([x, y, 8.0]), tolerance());
            place == Ok(PointInFace::Inside)
        };
        let top = body.faces().iter().map(|(h, _)| h).find(is_top).unwrap();
        let vertices: Vec<_> = at
            .iter()
            .map(|&[x, y]| on_cube(&body, top, p([x, y, 8.0])))
            .collect();
        let cut = split_edges(&body, Operand::First, &vertices, tolerance()).unwrap();
        let name = EntityRef::face(body.faces().id(top).unwrap());
        let edges = strokes
            .into_iter()
            .map(|(curve, ends)| {
                let surface = body.faces().get(top).unwrap().surface();
                let pcurve = closed_form_pcurve(curve.as_ref(), surface, tolerance()).unwrap();
                ArcEdge {
                    faces: [top, top],
                    names: [name, name],
                    ends: Some(ends),
                    curve,
                    pcurves: [pcurve.clone(), pcurve],
                    tolerance: None,
                    held: None,
                    sides: None,
                }
            })
            .collect();
        Self {
            cut,
            vertices,
            edges,
            tolerance: tolerance(),
        }
    }

    /// Straight strokes between these pairs of vertices.
    fn lines(at: &[[f64; 2]], pairs: &[[usize; 2]]) -> Self {
        Self::new(at, straight(at, pairs))
    }

    fn try_split(&self) -> Result<SplitFaces, SplitFaceError> {
        let before = record(&self.cut.body);
        let made = split_faces(
            &self.cut,
            Operand::First,
            &self.edges,
            &self.vertices,
            self.tolerance,
        );
        assert_eq!(record(&self.cut.body), before);
        made
    }

    /// The areas of the pieces of the top.
    fn areas(&self) -> Vec<f64> {
        let made = self.try_split().unwrap_or_else(|e| panic!("{e:?}"));
        for (edge, &halfedge) in self.edges.iter().zip(&made.arcs) {
            let start = made.body.halfedges().get(halfedge).unwrap();
            let own = made.body.edges().get(start.edge()).unwrap().halfedge();
            assert_eq!(own, halfedge);
            assert_eq!(Some(start.origin()), made.vertices[edge.ends.unwrap()[0]]);
        }
        let mut found = pieces(&self.cut.body, &made, self.edges.len());
        assert_eq!(found.len(), 1);
        found.remove(0)
    }

    fn refused(&self) -> SplitFaceError {
        self.try_split().map(|_| ()).unwrap_err()
    }
}

/// The new vertex at `at`: a vertex of the body, on an edge, or in `face`.
fn on_cube(body: &Body, face: Handle<Face>, at: Point3) -> NewVertex {
    let mut found = NewVertex {
        position: at,
        tolerance: None,
        old: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    match locate_in_face(body, face, at, tolerance()).unwrap() {
        PointInFace::OnVertex(vertex) => found.old.push((Operand::First, vertex)),
        PointInFace::OnEdge(edge) => {
            let curve = body.edges().get(edge).unwrap().curve();
            found.edges.push(EdgeAt {
                side: Operand::First,
                edge,
                parameter: parameter_on(curve, at, tolerance()).unwrap(),
            });
        }
        _ => {}
    }
    found
}

/// Every order of `n` things.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut all = Vec::new();
    for order in orders(n - 1) {
        for place in 0..n {
            let mut order = order.clone();
            order.insert(place, n - 1);
            all.push(order);
        }
    }
    all
}

/// Every order of these strokes, each way round.
fn every_way(at: &[[f64; 2]], pairs: &[[usize; 2]], want: &[f64]) {
    for order in orders(pairs.len()) {
        for ways in 0..1 << pairs.len() {
            let pairs: Vec<_> = order
                .iter()
                .map(|&i| {
                    let [a, b] = pairs[i];
                    if ways >> i & 1 == 0 { [a, b] } else { [b, a] }
                })
                .collect();
            let found = Drawn::lines(at, &pairs).areas();
            assert_areas(&[found], &[want]);
        }
    }
}

#[test]
fn two_chains_that_cross_give_four_pieces_in_every_order_and_direction() {
    let at = [[0.0, 3.0], [8.0, 5.0], [2.0, 0.0], [6.0, 8.0], [4.0, 4.0]];
    let pairs = [[0, 4], [4, 1], [2, 4], [4, 3]];
    every_way(&at, &pairs, &[10.0, 10.0, 22.0, 22.0]);
}

// The chain starts and ends at a corner of the face.
#[test]
fn a_chain_back_to_its_first_vertex_leaves_into_the_right_corners() {
    let at = [[4.0, 1.0], [1.0, 4.0], [0.0, 0.0]];
    every_way(&at, &[[2, 0], [0, 1], [1, 2]], &[7.5, 56.5]);
}

// The triangle of the test above, and the diagonal through it.
#[test]
fn chains_that_share_a_corner_and_cross_give_the_same_pieces_in_any_order() {
    let at = [[4.0, 1.0], [1.0, 4.0], [0.0, 0.0], [2.5, 2.5], [8.0, 8.0]];
    let pairs = [[2, 0], [3, 0], [3, 1], [1, 2], [2, 3], [4, 3]];
    for order in orders(6).iter().step_by(37) {
        let pairs: Vec<_> = order.iter().map(|&i| pairs[i]).collect();
        let found = Drawn::lines(&at, &pairs).areas();
        assert_areas(&[found], &[&[3.75, 3.75, 28.25, 28.25]]);
    }
}

fn is_tangent(error: &SplitFaceError) -> bool {
    matches!(
        error,
        SplitFaceError::Fault(BooleanFault::TangentContact { .. })
    )
}

#[test]
fn a_line_along_an_edge_is_a_tangent_contact_and_one_out_of_the_face_has_no_corner() {
    let along = Drawn::lines(&[[2.0, 0.0], [5.0, 0.0]], &[[0, 1]]).refused();
    assert!(is_tangent(&along), "{along:?}");
    for pair in [[0, 1], [1, 0]] {
        let out = Drawn::lines(&[[8.0, 3.0], [12.0, 3.0]], &[pair]).refused();
        assert!(
            matches!(out, SplitFaceError::NoCorner { found: 0, .. }),
            "{out:?}"
        );
    }
}

// The angular tolerance is a sixteenth of a radian, and the line leaves the
// edge at a sixty-fourth.
#[test]
fn a_line_near_an_edge_is_told_from_it_exactly() {
    let at = [[0.0, 0.0], [8.0, 0.125]];
    let mut drawn = Drawn::lines(&at, &[[0, 1]]);
    drawn.tolerance = Tolerance::new(T, 1.0 / 16.0).unwrap();
    assert_areas(&[drawn.areas()], &[&[0.5, 63.5]]);
}

/// An arc of radius 2 from (4, 0), at `angle` to the edge there, by a quarter
/// turn to a point inside, and a line on from there to the edge `x = 8`.
fn bent(angle: f64, tolerance: Tolerance) -> Drawn {
    let (sin, cos) = angle.sin_cos();
    let centre = p([4.0 - 2.0 * sin, 2.0 * cos, 8.0]);
    let place = Frame::new(centre, v([0.0, 0.0, 1.0]), v([sin, -cos, 0.0]), tolerance).unwrap();
    let quarter = ParameterRange::new(0.0, FRAC_PI_2).unwrap();
    let arc = Circle::new(place, 2.0, quarter, tolerance).unwrap();
    let end = arc.evaluate(FRAC_PI_2).unwrap();
    let side = p([8.0, end.y, 8.0]);
    let line = Line::between(end, side, tolerance).unwrap();
    let strokes: Vec<Stroke> = vec![(Arc::new(arc), [0, 1]), (Arc::new(line), [1, 2])];
    let mut drawn = Drawn::new(&[[4.0, 0.0], [end.x, end.y], [8.0, end.y]], strokes);
    drawn.tolerance = tolerance;
    drawn
}

// Exactly at the tolerance is tested on the directions alone, in `corner`.
#[test]
fn a_curve_that_leaves_along_an_edge_by_under_the_angular_tolerance_is_a_contact() {
    let angular = 1.0 / 1024.0;
    let tolerance = Tolerance::new(T, angular).unwrap();
    for near in [0.0, 0.5, 0.9999, -0.5, -0.9999] {
        let found = bent(near * angular, tolerance).refused();
        assert!(is_tangent(&found), "{near}: {found:?}");
    }
    for over in [1.0001, 2.0, 100.0] {
        let found = bent(over * angular, tolerance).areas();
        assert_eq!(found.len(), 2, "{over}");
    }
    let out = bent(-1.0001 * angular, tolerance).refused();
    assert!(
        matches!(out, SplitFaceError::NoCorner { found: 0, .. }),
        "{out:?}"
    );
    // The strip of 4 by 2 without a quarter of the disc.
    let straight = bent(1e-9, self::tolerance()).areas();
    assert_areas(&[straight], &[&[8.0 - PI, 56.0 + PI]]);
}

#[test]
fn chains_that_part_no_face_are_errors() {
    let loose = Drawn::lines(&[[0.0, 4.0], [4.0, 4.0]], &[[0, 1]]).refused();
    assert!(
        matches!(loose, SplitFaceError::LooseChain { .. }),
        "{loose:?}"
    );
    let triangle = [[2.0, 2.0], [4.0, 2.0], [3.0, 4.0]];
    let mut inside = Drawn::lines(&triangle, &[[0, 1], [1, 2], [2, 0]]);
    assert_areas(&[inside.areas()], &[&[2.0, 62.0]]);
    // An open line that is said to be closed, beside the triangle and alone.
    inside.edges[2].ends = None;
    let found = inside.refused();
    assert!(
        matches!(found, SplitFaceError::NotOnBoundary { .. }),
        "{found:?}"
    );
    inside.edges.truncate(1);
    inside.edges[0].ends = None;
    let found = inside.refused();
    assert!(
        matches!(found, SplitFaceError::NotOnBoundary { .. }),
        "{found:?}"
    );
}

// The arcs of a chain with a loose end are not dropped where another chain
// splits the face.
#[test]
fn a_loose_end_beside_a_whole_chain_is_an_error() {
    let at = [[0.0, 4.0], [8.0, 4.0], [4.0, 0.0], [4.0, 2.0]];
    let found = Drawn::lines(&at, &[[0, 1], [2, 3]]).refused();
    assert!(
        matches!(found, SplitFaceError::LooseChain { .. }),
        "{found:?}"
    );
}

#[test]
fn chains_that_cross_with_no_vertex_are_an_error() {
    let at = [[0.0, 4.0], [8.0, 4.0], [4.0, 0.0], [4.0, 8.0]];
    let found = Drawn::lines(&at, &[[0, 1], [2, 3]]).refused();
    assert!(
        matches!(found, SplitFaceError::EndsApart { .. }),
        "{found:?}"
    );
}

/// Makes the arc `index` a spline of one piece with these control points.
fn bend(drawn: &mut Drawn, index: usize, points: &[[f64; 2]]) {
    let edge = &mut drawn.edges[index];
    let face = drawn.cut.body.faces().get(edge.faces[0]).unwrap();
    let plane = face.surface().as_any().downcast_ref::<Plane>().unwrap();
    let frame = *plane.frame();
    let degree = points.len() - 1;
    let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
    let knots = KnotVector::new(degree, knots).unwrap();
    let weights = vec![1.0; points.len()];
    let space: Vec<_> = points.iter().map(|&[x, y]| p([x, y, 8.0])).collect();
    let flat = space.iter().map(|&at| at - frame.origin());
    let flat = flat.map(|at| Point2::new(at.dot(frame.x_axis()), at.dot(frame.y_axis())));
    let on = NurbsCurve2::new(knots.clone(), flat.collect(), weights.clone()).unwrap();
    let on: Arc<dyn geometry::Curve2 + Send + Sync> = Arc::new(on);
    edge.curve = Arc::new(NurbsCurve::new(knots, space, weights).unwrap());
    edge.pcurves = [on.clone(), on];
}

#[test]
fn a_closed_curve_from_one_corner_is_an_error() {
    let at = [[0.0, 0.0], [8.0, 0.0], [4.0, 4.0]];
    let mut drawn = Drawn::lines(&at, &[[0, 2], [2, 1]]);
    let place = frame(&world(), [4.0, 5.0, 8.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]);
    let round = Circle::new(place, 1.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let round = Drawn::new(&at, vec![(Arc::new(round), [2, 2])]);
    let mut round = round.edges.into_iter().next().unwrap();
    (round.faces, round.names) = (drawn.edges[0].faces, drawn.edges[0].names);
    drawn.edges.push(round);
    assert_areas(&[drawn.areas()], &[&[PI, 16.0, 48.0 - PI]]);
    // A curve whose two ends leave the vertex in one direction.
    let points = [4.0, 6.0, 6.0, 7.0, 6.0, 4.0].into_iter();
    let points = points.zip([4.0, 4.0, 2.0, 6.0, 4.0, 4.0]);
    let points: Vec<_> = points.map(|(y, x)| [x, y]).collect();
    bend(&mut drawn, 2, &points);
    let found = drawn.refused();
    assert!(
        matches!(found, SplitFaceError::ClosedAtCorner { .. }),
        "{found:?}"
    );
}

#[test]
fn an_arc_stores_what_it_needs_to_reach_a_vertex_from_the_tolerance_on() {
    let at = [[0.0, 4.0], [4.0, 4.0], [8.0, 4.0]];
    let over = |off: f64| {
        let mut drawn = Drawn::lines(&at, &[[0, 1], [1, 2]]);
        drawn.vertices[1].position = p([4.0, 4.0, 8.0 + off]);
        drawn
    };
    let stored = |off: f64| {
        let drawn = over(off);
        assert_areas(&[drawn.areas()], &[&[32.0, 32.0]]);
        let made = drawn.try_split().unwrap();
        let of = |h: &Handle<HalfEdge>| made.body.halfedges().get(*h).unwrap().edge();
        let of = |h| made.body.edges().get(of(h)).unwrap().tolerance();
        let found: Vec<_> = made.arcs.iter().map(of).collect();
        assert_eq!(found[0], found[1]);
        found[0]
    };
    let under = (8.0 + T).next_down() - 8.0;
    assert_eq!(stored(under), None);
    for off in [T, (8.0 + T).next_up() - 8.0, 9.0 * T] {
        let kept = stored(off).unwrap();
        assert!(kept > off && kept < off * (1.0 + 1e-12), "{off}: {kept}");
    }
    let found = over(11.0 * T).refused();
    assert!(
        matches!(
            found,
            SplitFaceError::Fault(BooleanFault::ToleranceExceeded { .. })
        ),
        "{found:?}"
    );
}

// The third arc comes to the vertex between the other two. All three are within
// the tolerance of the vertex, and it is farther than that from one of them.
#[test]
fn an_arc_stores_what_it_needs_to_reach_the_edges_on_either_side_of_it() {
    let at = [[0.0, 4.0], [4.0, 4.0], [8.0, 4.0], [4.0, 0.0]];
    let far = 0.6 * T;
    for [left, down, right] in [[-far, far, 0.0], [0.0, -far, far]] {
        let line = |[x, y]: [f64; 2], off: f64, end| -> Stroke {
            let (a, b) = (p([x, y, 8.0]), p([4.0 + off, 4.0, 8.0]));
            (
                Arc::new(Line::between(a, b, tolerance()).unwrap()),
                [end, 1],
            )
        };
        let strokes = vec![
            line(at[0], left, 0),
            line(at[2], right, 2),
            line(at[3], down, 3),
        ];
        let drawn = Drawn::new(&at, strokes);
        let made = drawn.try_split().unwrap();
        let found = pieces(&drawn.cut.body, &made, 3);
        assert_areas_within(&found, &[&[16.0, 16.0, 32.0]], 8.0 * T);
        let last = made.body.halfedges().get(made.arcs[2]).unwrap().edge();
        let kept = made.body.edges().get(last).unwrap().tolerance().unwrap();
        assert!((kept - 2.0 * far).abs() < 1e-12, "{kept}");
    }
}

#[test]
fn an_edge_keeps_the_tolerance_of_its_arc() {
    let at = [[0.0, 4.0], [8.0, 4.0]];
    let mut drawn = Drawn::lines(&at, &[[0, 1]]);
    drawn.edges[0].tolerance = Some(2.0 * T);
    let made = drawn.try_split().unwrap();
    let edge = made.body.halfedges().get(made.arcs[0]).unwrap().edge();
    let edge = made.body.edges().get(edge).unwrap();
    assert_eq!(edge.tolerance(), Some(2.0 * T));
}

#[test]
fn a_new_vertex_in_a_face_takes_its_stored_tolerance() {
    let at = [[0.0, 4.0], [4.0, 4.0], [8.0, 4.0]];
    let mut drawn = Drawn::lines(&at, &[[1, 0], [1, 2]]);
    drawn.vertices[1].tolerance = Some(3.0 * T);
    let made = drawn.try_split().unwrap();
    let vertex = made.vertices[1].unwrap();
    let vertex = made.body.vertices().get(vertex).unwrap();
    assert_eq!(vertex.position(), p([4.0, 4.0, 8.0]));
    assert_eq!(vertex.tolerance(), Some(3.0 * T));
}

#[test]
fn a_body_with_no_arcs_is_a_copy() {
    let mut drawn = Drawn::lines(&[[0.0, 4.0], [8.0, 4.0]], &[]);
    drawn.edges.clear();
    let made = drawn.try_split().unwrap();
    assert_eq!(record(&made.body), record(&drawn.cut.body));
    assert!(made.arcs.is_empty());
}

mod holes;
