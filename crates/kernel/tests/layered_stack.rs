//! The layered builder with more than one layer: stacks of prisms and frustums
//! whose faces are all planes.

use crate::layered::{Prism, Stack, build_and_check, made, regular, stack, volume};
use kernel::{Inventory, Kind, LayeredBody, LayeredError, LayeredPart, LayeredRole};
use numeric::Tolerance;
use topology::{
    Body, Entity, Fault, GeometricError, IdSource, MeasureOptions, MisfitKind, TopologyError,
};

pub fn rectangle() -> Vec<[f64; 2]> {
    vec![[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]]
}

/// The outline at each height, unscaled.
pub fn straight(outline: Vec<[f64; 2]>, heights: &[f64]) -> Prism {
    let rings: Vec<_> = heights.iter().map(|&z| (1.0, [0.0, 0.0, z])).collect();
    stack(outline, &rings)
}

/// `layers` layers that narrow and widen in turn, each leaning its own way, so
/// that no two side faces are on one plane.
pub fn zigzag(segments: usize, layers: usize) -> Prism {
    let ring = |k: usize| {
        let scale = if k.is_multiple_of(2) { 1.0 } else { 0.6 };
        let k = k as f64;
        (scale, [0.1 * k * k, -0.2 * k, 1.5 * k])
    };
    let rings: Vec<_> = (0..=layers).map(ring).collect();
    stack(regular(segments), &rings)
}

fn build(prism: &Prism) -> LayeredBody {
    prism.parts().build(IdSource::new()).unwrap()
}

pub fn assert_close(found: f64, expected: f64) {
    assert!(
        (found - expected).abs() <= 1e-9 * expected.abs(),
        "{found} {expected}"
    );
}

#[test]
fn counts_follow_the_segments_and_layers() {
    for segments in [3, 4, 5, 17] {
        for layers in [1, 2, 3, 6] {
            build_and_check(&zigzag(segments, layers));
        }
    }
    build_and_check(&zigzag(3, 40));
}

/// Vertices, edges and faces worked by hand.
#[test]
fn counts_of_small_stacks() {
    for (segments, layers, expected) in [
        (3, 1, [6, 9, 5]),
        (3, 2, [9, 15, 8]),
        (4, 1, [8, 12, 6]),
        (4, 2, [12, 20, 10]),
        (5, 3, [20, 35, 17]),
    ] {
        let inventory = Inventory::of(build(&zigzag(segments, layers)).body());
        let counts = [Kind::Vertex, Kind::Edge, Kind::Face].map(|kind| inventory.count(kind));
        assert_eq!(counts, expected, "{segments} {layers}");
    }
}

/// A box of 2 by 3 by 7, cut at height 5: volume 2 * 3 * 7, area
/// 2 * (2 * 3) + 2 * (2 + 3) * 7.
#[test]
fn a_box_of_two_layers() {
    let built = build_and_check(&straight(rectangle(), &[0.0, 5.0, 7.0]));
    assert_close(volume(&built), 42.0);
    let area = built.body().area(&MeasureOptions::default()).unwrap();
    assert_close(area.value(), 82.0);
}

/// A box of 4 by 4 by 3 under a frustum that narrows to 2 by 2 over a height of
/// 3: 48 + 3 / 3 * (16 + 8 + 4).
#[test]
fn a_frustum_on_a_box() {
    let square = vec![[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
    let rings = [
        (1.0, [0.0; 3]),
        (1.0, [0.0, 0.0, 3.0]),
        (0.5, [0.0, 0.0, 6.0]),
    ];
    let built = build_and_check(&stack(square, &rings));
    assert_close(volume(&built), 76.0);
}

/// One surface behind the sides of every layer, and one p-curve on both sides
/// of a ring between them: the faces are not merged.
#[test]
fn layers_that_share_their_surfaces_keep_their_own_faces() {
    let mut prism = straight(rectangle(), &[0.0, 5.0, 7.0]);
    prism.flush = true;
    build_and_check(&prism);

    let mut parts = prism.parts();
    parts.more[0].sides = parts.sides.clone();
    for edge in &mut parts.end.1 {
        edge.along = edge.against.clone();
    }
    let built = parts.build(IdSource::new()).unwrap();
    let body = built.body();
    body.validate_geometry(Tolerance::default()).unwrap();
    assert_close(volume(&built), 42.0);
    assert_eq!(body.faces().len(), 10);
    for i in 0..4 {
        let [lower, upper] = [0, 1].map(|layer| {
            let side = made(&built, Kind::Face, LayeredRole::Side { layer }, Some(i));
            let face = body.faces().handle(side.id).unwrap();
            body.faces().get(face).unwrap().surface()
        });
        assert!(std::ptr::addr_eq(lower, upper));
    }
}

/// Turning one side's plane round, with its p-curves, leaves the solid the
/// same, whichever layer it is in.
#[test]
fn each_side_keeps_the_sense_given_for_it() {
    for layer in 0..3 {
        for i in 0..3 {
            let role = LayeredRole::Side { layer };
            let mut prism = zigzag(3, 3);
            prism.inward = Some((role, i));
            let built = build_and_check(&prism);
            let turned = made(&built, Kind::Face, role, Some(i)).id;
            let faces = built.body().faces();
            for (handle, face) in faces.iter() {
                assert_eq!(face.same_sense(), faces.id(handle).unwrap() != turned);
            }
        }
    }
}

/// Stacking downwards turns the whole solid inside out: only the sign of the
/// volume shows it.
#[test]
fn a_stack_downwards_is_inside_out() {
    let built = build_and_check(&straight(rectangle(), &[0.0, -5.0, -7.0]));
    assert_close(volume(&built), -42.0);
}

/// The second layer comes back through the first. The checks pass, and the
/// volume is that of the end above the start: 2 * 3 * 3, and positive.
#[test]
fn a_stack_that_folds_back_passes_the_checks() {
    let built = build_and_check(&straight(rectangle(), &[0.0, 5.0, 3.0]));
    assert_close(volume(&built), 18.0);
}

/// A ring that goes clockwise between caps that face out.
#[test]
fn a_clockwise_ring_is_refused_by_the_check() {
    let mut outline = rectangle();
    outline.reverse();
    let built = build(&straight(outline, &[0.0, 5.0, 7.0]));
    let body = built.body();
    let error = body.validate(Tolerance::default()).unwrap_err();
    assert_eq!(error.fault, Fault::WrongLoopWinding);
    let Entity::Loop(bound) = error.entity else {
        panic!("{error}");
    };
    let face = body.loops().get(bound).unwrap().face();
    let cap = made(&built, Kind::Face, LayeredRole::StartCap, None);
    assert_eq!(body.faces().id(face).unwrap(), cap.id);
}

/// A second layer whose geometry is all 5e-5 to the side of the ring it stands
/// on, over the session's 1e-5.
fn stack_with_a_step() -> LayeredBody {
    let heights = [0.0, 5.0, 7.0];
    let mut moved = straight(rectangle(), &heights);
    for (_, shift) in &mut moved.rings {
        shift.x += 5e-5;
    }
    let (mut parts, moved) = (straight(rectangle(), &heights).parts(), moved.parts());
    parts.more = moved.more;
    parts.caps[1] = moved.caps[1].clone();
    parts.build(IdSource::new()).unwrap()
}

/// Stores a tolerance on the vertices and on the edges of ring 1.
fn loosen_ring(built: LayeredBody, vertices: Option<f64>, edges: Option<f64>) -> Body {
    let ids = |kind, role| [0, 1, 2, 3].map(|i| made(&built, kind, role, Some(i)).id);
    let ring_vertices = ids(Kind::Vertex, LayeredRole::RingVertex { ring: 1 });
    let ring_edges = ids(Kind::Edge, LayeredRole::RingEdge { ring: 1 });
    let (mut body, _) = built.into_parts();
    for id in ring_vertices {
        let vertex = body.vertices().handle(id).unwrap();
        body.set_vertex_tolerance(vertex, vertices).unwrap();
    }
    for id in ring_edges {
        let edge = body.edges().handle(id).unwrap();
        body.set_edge_tolerance(edge, edges).unwrap();
    }
    body
}

/// Layers that meet only within a tolerance are for the caller to loosen, on
/// the vertices and the edges of the ring between them.
#[test]
fn a_step_between_layers_needs_a_tolerance_on_its_ring() {
    let limit = Tolerance::default().max_entity_linear();
    let misfit = |vertices, edges| {
        let body = loosen_ring(stack_with_a_step(), vertices, edges);
        match body.validate_geometry(Tolerance::default()) {
            Ok(()) => None,
            Err(GeometricError::Misfit(misfit)) => Some(Ok(misfit.kind)),
            Err(GeometricError::Structure(error)) => Some(Err(error.fault)),
            Err(error) => panic!("{error}"),
        }
    };
    assert_eq!(misfit(None, None), Some(Ok(MisfitKind::VertexOffCurve)));
    assert_eq!(
        misfit(Some(6e-5), None),
        Some(Ok(MisfitKind::PcurveOffCurve))
    );
    assert_eq!(misfit(Some(6e-5), Some(6e-5)), None);
    assert_eq!(misfit(Some(limit), Some(limit)), None);
    let over = Some(limit.next_up());
    let too_loose = Some(Err(Fault::ToleranceTooLoose));
    assert_eq!(misfit(over, Some(limit)), too_loose);
    assert_eq!(misfit(Some(limit), over), too_loose);
}

/// Two layers of 5e-5 whose vertices all store 1e-4: the middle ring coincides
/// with both others, which are apart when exactly 1e-4 is between them.
#[test]
fn layers_thinner_than_their_vertices_tolerance() {
    let limit = Tolerance::default().max_entity_linear();
    let check = |top: f64| {
        let built = build(&straight(rectangle(), &[0.0, limit / 2.0, top]));
        let role = LayeredRole::RingVertex { ring: 1 };
        let middle = made(&built, Kind::Vertex, role, Some(0));
        let (mut body, _) = built.into_parts();
        let vertices: Vec<_> = body.vertices().iter().map(|(vertex, _)| vertex).collect();
        for vertex in vertices {
            body.set_vertex_tolerance(vertex, Some(limit)).unwrap();
        }
        let middle = body.vertices().handle(middle.id).unwrap();
        (body.validate(Tolerance::default()), Entity::Vertex(middle))
    };
    let (found, middle) = check(limit);
    let error = found.unwrap_err();
    assert_eq!(error.fault, Fault::CoincidenceNotTransitive);
    assert_eq!(error.entity, middle);
    assert_eq!(check(limit.next_down()).0, Ok(()));
}

/// One too few and one too many of each list of the second layer.
#[test]
fn lists_of_a_later_layer_are_counted() {
    for (layer, count) in [(1, 4), (1, 6), (2, 4), (2, 6)] {
        let ring = layer + 1;
        let spoilt = [
            (
                LayeredPart::RingPoints { ring },
                format!("points of ring {ring}"),
            ),
            (
                LayeredPart::RingEdges { ring },
                format!("edges of ring {ring}"),
            ),
            (
                LayeredPart::Uprights { layer },
                format!("uprights of layer {layer}"),
            ),
            (
                LayeredPart::Sides { layer },
                format!("sides of layer {layer}"),
            ),
        ];
        for (expected, name) in spoilt {
            let mut parts = zigzag(5, 3).parts();
            let other = zigzag(count, 3).parts().more.swap_remove(layer - 1);
            let spoil = &mut parts.more[layer - 1];
            match expected {
                LayeredPart::RingPoints { .. } => spoil.end.0 = other.end.0,
                LayeredPart::RingEdges { .. } => spoil.end.1 = other.end.1,
                LayeredPart::Uprights { .. } => spoil.uprights = other.uprights,
                _ => spoil.sides = other.sides,
            }
            let error = parts.build(IdSource::new()).unwrap_err();
            assert!(matches!(error, LayeredError::WrongCount { part, .. } if part == expected));
            assert_eq!(error.to_string(), format!("{count} {name}, expected 5"));
        }
    }
}

/// With both layers wrong, the error names the earlier one.
#[test]
fn the_first_wrong_list_is_named() {
    let mut parts = zigzag(5, 2).parts();
    parts.sides.pop();
    parts.more[0].end.0.pop();
    let error = parts.build(IdSource::new()).unwrap_err();
    assert_eq!(error.to_string(), "4 sides of layer 0, expected 5");
}

#[test]
fn a_point_of_a_later_ring_that_is_not_finite_is_refused() {
    for i in [0, 2] {
        let mut parts = zigzag(3, 3).parts();
        parts.more[1].end.0[i].y = f64::INFINITY;
        let error = parts.build(IdSource::new()).unwrap_err();
        assert_eq!(error, TopologyError::NonFinitePosition.into());
    }
}
