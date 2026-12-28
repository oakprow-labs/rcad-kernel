//! The p-curves that `closed_form_pcurve` gives on a cylinder, a cone, a
//! sphere and a torus are lines, which is what `place_loops` moves, and a
//! closed circle's goes through `place_loops` to exactly one turn. A face
//! whose only loop is the equator has no width in `v`.

use super::fixtures::*;
use numeric::Tolerance;
use rcad_geometry::{
    Circle, Cone, Curve, Cylinder, Frame, Line, Line2, LoopPcurve, ParameterRange, Point3, Sphere,
    Surface, Torus, Vector3, closed_form_pcurve, place_loops,
};
use std::f64::consts::{FRAC_PI_2, TAU};

fn t() -> Tolerance {
    Tolerance::default()
}

fn at(origin: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t(),
    )
    .unwrap()
}

/// The p-curve of `curve` on `surface`, which must be a line.
fn line_of(what: &str, curve: &dyn Curve, surface: &dyn Surface) -> Line2 {
    let pcurve =
        closed_form_pcurve(curve, surface, t()).unwrap_or_else(|| panic!("{what}: no closed form"));
    *pcurve
        .as_any()
        .downcast_ref::<Line2>()
        .unwrap_or_else(|| panic!("{what}: a closed form on a periodic surface is a Line2"))
}

fn shapes() -> (Cylinder, Cone) {
    let full = ParameterRange::FULL_TURN;
    (
        Cylinder::new(world(), 2.0, full, range(-1.0, 1.0), t()).unwrap(),
        Cone::new(world(), 2.0, 0.5, full, range(-1.0, 3.0), t()).unwrap(),
    )
}

#[test]
fn each_closed_circle_on_a_cylinder_or_cone_is_a_line_and_is_placed_in_exactly_a_turn() {
    let (cylinder, cone) = shapes();
    let full = ParameterRange::FULL_TURN;
    let cone_rim = 2.0 + 0.5f64.tan();
    let rows: [(&str, &dyn Surface, Circle); 2] = [
        (
            "a circle on a cylinder",
            &cylinder,
            Circle::new(at([0.0, 0.0, 0.5]), 2.0, full, t()).unwrap(),
        ),
        (
            "a circle on a cone",
            &cone,
            Circle::new(at([0.0, 0.0, 1.0]), cone_rim, full, t()).unwrap(),
        ),
    ];
    for (what, surface, circle) in rows {
        let line = line_of(what, &circle, surface);
        let mut loops = vec![vec![LoopPcurve::new(line, true)]];
        let extent = place_loops(surface, &mut loops, &mut [], t()).unwrap();
        assert_eq!(extent.u.1, extent.u.0 + TAU, "{what}");
        assert_eq!((extent.u.0 / GRID).fract(), 0.0, "{what}: on the grid");
    }
}

#[test]
fn a_ruling_of_each_is_a_line_too() {
    let (cylinder, cone) = shapes();
    let ruling = Line::new(
        Point3::new(0.0, 2.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        range(-1.0, 1.0),
        t(),
    )
    .unwrap();
    line_of("ruling on a cylinder", &ruling, &cylinder);
    let slanted = Line::new(
        Point3::new(2.0, 0.0, 0.0),
        Vector3::new(0.5f64.sin(), 0.0, 0.5f64.cos()),
        range(-0.5, 1.0),
        t(),
    )
    .unwrap();
    line_of("ruling on a cone", &slanted, &cone);
}

fn sphere() -> Sphere {
    let (full, v) = (ParameterRange::FULL_TURN, range(-FRAC_PI_2, FRAC_PI_2));
    Sphere::new(world(), 2.0, full, v, t()).unwrap()
}

fn torus() -> Torus {
    let full = ParameterRange::FULL_TURN;
    Torus::new(world(), 3.0, 1.0, full, full, t()).unwrap()
}

#[test]
fn each_closed_circle_on_a_sphere_or_torus_is_a_line_and_is_placed_in_exactly_a_turn() {
    let (sphere, torus) = (sphere(), torus());
    let full = ParameterRange::FULL_TURN;
    let latitude = 2.0 * 0.5f64.cos();
    let rows: [(&str, &dyn Surface, Circle); 2] = [
        (
            "a circle of latitude on a sphere",
            &sphere,
            Circle::new(at([0.0, 0.0, 2.0 * 0.5f64.sin()]), latitude, full, t()).unwrap(),
        ),
        (
            "a parallel on a torus",
            &torus,
            Circle::new(at([0.0, 0.0, 0.0]), 4.0, full, t()).unwrap(),
        ),
    ];
    for (what, surface, circle) in rows {
        let line = line_of(what, &circle, surface);
        let mut loops = vec![vec![LoopPcurve::new(line, true)]];
        let extent = place_loops(surface, &mut loops, &mut [], t()).unwrap();
        assert_eq!(extent.u.1, extent.u.0 + TAU, "{what}");
        assert_eq!((extent.u.0 / GRID).fract(), 0.0, "{what}: on the grid");
    }
}

#[test]
fn a_meridian_and_a_tube_circle_are_lines_too() {
    let frame = |origin: [f64; 3]| {
        let up = Vector3::new(0.0, 1.0, 0.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        Frame::new(Point3::new(origin[0], origin[1], origin[2]), up, x, t()).unwrap()
    };
    let meridian = Circle::new(frame([0.0; 3]), 2.0, range(0.0, FRAC_PI_2), t()).unwrap();
    let half = line_of("meridian", &meridian, &sphere());
    assert_eq!(half.velocity().u, 0.0);

    let torus = torus();
    let full = ParameterRange::FULL_TURN;
    let tube = Circle::new(frame([3.0, 0.0, 0.0]), 1.0, full, t()).unwrap();
    let line = line_of("tube", &tube, &torus);
    assert_eq!(line.velocity().u, 0.0);
    let mut loops = vec![vec![LoopPcurve::new(line, true)]];
    let extent = place_loops(&torus, &mut loops, &mut [], t()).unwrap();
    assert_eq!(
        extent.v.1,
        extent.v.0 + TAU,
        "the tube circle is a turn in v"
    );
    assert_eq!(extent.u.0, extent.u.1, "and has no width in u");
}

#[test]
fn a_face_with_only_its_equator_has_no_width_in_v() {
    let sphere = sphere();
    let equator = Circle::new(world(), 2.0, ParameterRange::FULL_TURN, t()).unwrap();
    let line = line_of("equator", &equator, &sphere);
    let mut loops = vec![vec![LoopPcurve::new(line, true)]];
    let extent = place_loops(&sphere, &mut loops, &mut [], t()).unwrap();
    assert_eq!(extent.v, (0.0, 0.0));
    assert_eq!(extent.u, (0.0, TAU));
}
