//! Boxes that miss each other by under one tolerance, through `run`: the
//! boolean leaves p-curves that do not quite meet, and the volume is that of
//! the loops closed across the gaps.

use super::*;
use crate::BooleanOptions;
use crate::boolean::run::run;

fn volume_of(
    operation: Operation,
    tolerance: Tolerance,
    boxes: [(Frame, [f64; 3]); 2],
) -> [f64; 2] {
    let bodies = boxes.map(|(at, size)| block(size, &at, tolerance).unwrap().body);
    let [first, second] = on_one_source(bodies.each_ref(), 0);
    let options = BooleanOptions::default().with_tolerance(tolerance);
    let result = run(operation, first, second, options).unwrap();
    let measured = result
        .body()
        .volume(&MeasureOptions::default().with_error(1e-9))
        .unwrap();
    [measured.value(), measured.error()]
}

#[test]
fn a_box_a_tolerance_short_of_a_face_gives_the_exact_union() {
    let mut random = Placements::new(2, 50.0, tolerance()).unwrap();
    let to = turned(&mut random, 40.0);
    let boxes = [
        (frame(&to, [2.0; 3], UP, RIGHT), [3.0; 3]),
        (
            frame(&to, [2.0 - T, 0.0, 1.0], UP, RIGHT),
            [1.0 + T, 3.0, 5.0],
        ),
    ];
    let [value, error] = volume_of(Operation::Union, tolerance(), boxes);
    // 27 and 15 (1 + T), less the 3 that they share.
    let exact = 39.0 + 15.0 * T;
    assert!(
        (value - exact).abs() <= error,
        "{value} +- {error}, {exact}"
    );
}

#[test]
fn boxes_at_an_angle_whose_edges_nearly_meet_are_measured_closed() {
    let tolerance = Tolerance::new(1e-5, 1e-11).unwrap();
    let v = |[x, y, z]: [f64; 3]| Vector3::new(x, y, z);
    // The edge of the second box runs along `e`, 0.45 of the tolerance out from
    // the upright of the first at (3, 3).
    let e = v([2.0, -2.0, 1.0]) * (1.0 / 3.0);
    let out = v([1.0, 1.0, 0.0]) * 0.5_f64.sqrt();
    let across = e.cross(out);
    let first = (out * -1.0 + across) * 0.5_f64.sqrt();
    let second = e.cross(first);
    let (first, second) = if second.dot(out) < 0.0 {
        (first, second)
    } else {
        (second, first)
    };
    let along = first.cross(second);
    let near = p([3.0, 3.0, 1.3]) + out * 4.5e-6;
    let tilted = Frame::new(near - along * 2.0, along, first, tolerance).unwrap();
    let world = Frame::new(p([0.0; 3]), v(UP), v(RIGHT), tolerance).unwrap();
    let boxes = [(world, [3.0; 3]), (tilted, [1.5, 1.2, 4.0])];
    let [value, _] = volume_of(Operation::Intersection, tolerance, boxes);
    // The two boxes as half-spaces, clipped against each other. The p-curves are
    // still off their edges, so the error does not cover what is left.
    let exact = 3.644_649_531_699_3;
    assert!((value - exact).abs() < 1e-9, "{value}, {exact}");
}
