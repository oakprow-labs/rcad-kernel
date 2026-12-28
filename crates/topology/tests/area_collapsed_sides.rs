//! The area and the volume contribution of a face with a side collapsed to a
//! point, at constant `u` and at constant `v`. Written before the code.
//!
//! Every shape has its area in closed form, and every body is measured with the
//! marker's path given in either direction, and again once inverted.

use crate::collapsed_bodies::{
    Along, Row, clamped, face, line2, mark, marked, path, sheet, sound_bodies, teardrop, tol, twin,
    unmark_all,
};
use geometry::{ParameterRange, Point3};
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, IdSource, Measure, MeasureOptions};
use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

/// How far the apex of each sheet is above the model's origin, so that the
/// face's contribution to the volume is not zero.
const HEIGHT: f64 = 2.0;

struct Case {
    name: &'static str,
    /// The side opposite the apex, relative to it.
    far: Row,
    /// The part of the side that the face covers.
    width: f64,
    area: f64,
    /// The area seen from above, positive for a normal that points up.
    projected: f64,
}

impl Case {
    fn body(&self, along: Along) -> Body {
        let apex = Point3::new(0.0, 0.0, HEIGHT);
        let near = Row {
            knots: self.far.knots.clone(),
            points: vec![apex; self.far.points.len()],
            weights: self.far.weights.clone(),
        };
        let far: Vec<_> = self.far.points.iter().map(|p| lifted(*p)).collect();
        sheet(&near, &far, apex, self.width, along).0
    }
}

fn lifted(p: Point3) -> Point3 {
    Point3::new(p.x, p.y, p.z + HEIGHT)
}

fn row(knots: KnotVector, points: &[[f64; 3]]) -> Row {
    Row {
        knots,
        points: points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        weights: vec![1.0; points.len()],
    }
}

/// A flat triangle, half of it, two unequal ones that meet at a break of the
/// surface, and a quarter of a cone of radius 3 and slant height 5, whose
/// normal points out and so down.
fn cases() -> [Case; 4] {
    let straight = || row(clamped(1, &[]), &[[0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]);
    let bent = [[0.0, 1.0, 0.0], [0.3, 2.0, 0.0], [1.0, 1.0, 0.0]];
    let mut arc = row(
        clamped(2, &[]),
        &[[3.0, 0.0, 4.0], [3.0, 3.0, 4.0], [0.0, 3.0, 4.0]],
    );
    arc.weights[1] = FRAC_1_SQRT_2;
    let case = |name, far, width, area, projected| Case {
        name,
        far,
        width,
        area,
        projected,
    };
    [
        case("triangle", straight(), 1.0, 0.5, 0.5),
        case("half the triangle", straight(), 0.5, 0.25, 0.25),
        case(
            "two triangles",
            row(clamped(1, &[0.3]), &bent),
            1.0,
            1.0,
            1.0,
        ),
        case("cone", arc, 1.0, 15.0 * PI / 4.0, -9.0 * PI / 4.0),
    ]
}

fn options() -> MeasureOptions {
    MeasureOptions::default().with_error(1e-9)
}

fn assert_bounded(measured: Measure, expected: f64, what: &str) {
    let off = (measured.value() - expected).abs();
    let error = measured.error();
    assert!(off <= error, "{what}: off by {off}, error {error}");
    assert!(error <= 1e-9, "{what}: error {error}");
}

fn assert_measures(body: &Body, area: f64, volume: f64, what: &str) {
    let (face, _) = body.faces().iter().next().unwrap();
    let measured = body.face_area(face, &options()).unwrap();
    assert_bounded(measured, area, &format!("{what}, area"));
    assert_eq!(body.area(&options()).unwrap(), measured, "{what}");
    let measured = body.face_volume(face, &options()).unwrap();
    assert_bounded(measured, volume, &format!("{what}, volume"));
}

/// Gives each marker's path from its other end, with the flag to match.
fn turn_paths(body: &mut Body) {
    for h in marked(body) {
        let marker = body.remove_collapsed_side(h).unwrap().unwrap();
        let domain = marker.pcurve().domain();
        let ends = [domain.end(), domain.start()]
            .map(|t| marker.pcurve().evaluate(t).unwrap())
            .map(|p| [p.u, p.v]);
        mark(body, h, path(ends[0], ends[1]), !marker.is_reversed());
    }
}

/// Measures the one face of a sheet with its paths either way, and inverted,
/// which leaves the area and changes the sign of the volume.
fn assert_each_way(mut body: Body, area: f64, volume: f64, what: &str) {
    for turned in [false, true] {
        let what = format!("{what}, turned {turned}");
        assert_eq!(body.validate(tol()), Ok(()), "{what}");
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{what}");
        assert_measures(&body, area, volume, &what);
        let mut inverted = body.duplicate();
        inverted.invert().unwrap();
        assert_measures(&inverted, area, -volume, &format!("{what}, inverted"));
        turn_paths(&mut body);
    }
}

#[test]
fn a_face_with_a_collapsed_side_has_its_area_and_volume() {
    for along in [Along::U, Along::V] {
        for case in cases() {
            let volume = HEIGHT * case.projected / 3.0;
            let what = format!("{}, {along:?}", case.name);
            assert_each_way(case.body(along), case.area, volume, &what);
        }
    }
}

/// The flat region between the x axis and the parabola from the origin through
/// `(1, 1 / 2)` to `(2, 0)`, on a surface that collapses at `u = 0` and at
/// `u = 1`. Its area is `2 / 3`.
fn lens() -> Body {
    let parabola = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]].map(|[x, y]| Point3::new(x, y, HEIGHT));
    let chord = parabola.map(|p| Point3::new(p.x, 0.0, HEIGHT));
    let net = chord.into_iter().zip(parabola).flat_map(|(a, b)| [a, b]);
    let (quadratic, linear) = (clamped(2, &[]), clamped(1, &[]));
    let surface = NurbsSurface::new(quadratic.clone(), linear, net.collect(), vec![1.0; 6]);
    let side = |points: [Point3; 3], v: f64| {
        let unit = ParameterRange::new(0.0, 1.0).unwrap();
        let curve = NurbsCurve::new(quadratic.clone(), points.to_vec(), vec![1.0; 3]);
        let pcurve = line2([0.0, v], [1.0, 0.0], unit);
        EdgeGeometry {
            curve: Arc::new(curve.unwrap()),
            along: pcurve.clone(),
            against: pcurve,
        }
    };
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(parabola[0], Arc::new(surface.unwrap()))
        .unwrap();
    let out = body
        .make_edge_vertex(Corner::LoneVertex(outer), parabola[2], side(chord, 0.0))
        .unwrap();
    let far = Corner::Before(twin(&body, out));
    let behind = body
        .make_edge_face(Corner::Before(out), far, side(parabola, 1.0), None)
        .unwrap();
    let back = twin(&body, behind);
    let removed = face(&body, behind);
    body.remove_face(removed).unwrap();
    body.set_kind(BodyKind::Sheet);
    mark(&mut body, back, path([1.0, 0.0], [1.0, 1.0]), false);
    mark(&mut body, out, path([0.0, 0.0], [0.0, 1.0]), true);
    body
}

#[test]
fn a_face_collapsed_at_both_ends_has_its_area_and_volume() {
    assert_each_way(lens(), 2.0 / 3.0, HEIGHT * 2.0 / 9.0, "lens");
}

// `dv` is zero along such a path, so nothing may change, to the last bit.
#[test]
fn a_marker_at_constant_v_leaves_every_measure_as_it_was() {
    type Measured = Vec<[u64; 4]>;
    let measured = |body: &Body| -> Measured {
        let faces = body.faces().iter().map(|(face, _)| {
            let area = body.face_area(face, &options()).unwrap();
            let volume = body.face_volume(face, &options()).unwrap();
            [area.value(), area.error(), volume.value(), volume.error()].map(f64::to_bits)
        });
        faces.collect()
    };
    let sheets = cases().map(|case| (case.name, case.body(Along::U)));
    let sound = sound_bodies().into_iter().chain([("teardrop", teardrop())]);
    for (name, mut body) in sound.chain(sheets) {
        let with = measured(&body);
        assert!(!marked(&body).is_empty(), "{name}");
        unmark_all(&mut body);
        assert_eq!(with, measured(&body), "{name}");
    }
}
