//! The area and volume of `topology` against the independent measure of P5-9,
//! on the results of booleans (docs/plan.md M1).
//!
//! `topology` returns an error with each value. P5-9 returns the value alone:
//! the error it states is the relative one in the notes of its module. The two
//! values must be `<=` the sum of those two errors apart.
//!
//! `topology` measures a volume about the origin of the model, and P5-9 about
//! the first vertex of the body. Where a p-curve is off its edge the two points
//! give two volumes, and the error of `topology` does not cover it: see "The
//! error of a measure does not cover p-curves that are off their edges" in
//! docs/enhancements.md. So the volumes are taken of a copy moved to have that
//! vertex at the origin, which makes the two points one. An area depends on no
//! point, and is compared where the body is.

use crate::boolean::{apart_boxes, boxed, boxed_at, corner_boxes, drum, frame, of_model, upright};
use geometry::{Frame, RigidTransform};
use numeric::Tolerance;
use rcad_kernel::{BooleanOptions, Operation, boolean};
use std::f64::consts::PI;
use test_bodies::{block, measure};
use topology::{Body, IdSource, MeasureOptions};

/// `test_bodies::measure` asks each integral for this relative error.
const INDEPENDENT_RELATIVE: f64 = 1e-10;

/// The tolerance of the cases near a tangency, that of the tests in `assemble`:
/// a power of two, so that the gaps are exact.
const T: f64 = 1.0 / 1024.0;

const OPERATIONS: [Operation; 3] = [
    Operation::Union,
    Operation::Intersection,
    Operation::Subtraction,
];

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn assert_within(found: topology::Measure, independent: f64, what: &str) {
    let off = (found.value() - independent).abs();
    let allowed = found.error() + INDEPENDENT_RELATIVE * independent.abs();
    assert!(
        off <= allowed,
        "{what}: {found:?} against {independent}, {off} apart, {allowed} allowed"
    );
}

fn assert_agree(body: &Body, what: &str) {
    let options = MeasureOptions::default();
    let area = body.area(&options).unwrap();
    assert_within(area, measure::area(body).unwrap(), &format!("{what}, area"));
    if body.faces().is_empty() {
        // P5-9 measures a volume from a vertex, and has none to give here.
        assert_eq!(body.volume(&options).unwrap().value(), 0.0, "{what}");
        let independent = measure::volume(body);
        assert_eq!(independent, Err(measure::OracleError::Empty), "{what}");
    } else {
        let home = with_first_vertex_at_origin(body);
        let volume = home.volume(&options).unwrap();
        let independent = measure::volume(&home).unwrap();
        assert_within(volume, independent, &format!("{what}, volume"));
    }
}

fn first_vertex(body: &Body) -> [f64; 3] {
    let (_, vertex) = body.vertices().iter().next().unwrap();
    let p = vertex.position();
    [p.x, p.y, p.z]
}

fn with_first_vertex_at_origin(body: &Body) -> Body {
    let back = first_vertex(body).map(|x| -x);
    let to = frame(back, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], tolerance());
    let mut home = body.duplicate();
    home.transform(&RigidTransform::new(to), tolerance())
        .unwrap();
    assert_eq!(first_vertex(&home), [0.0; 3]);
    home
}

fn made([a, b]: &[Body; 2], operation: Operation, t: Tolerance, what: &str) -> Body {
    let options = BooleanOptions::default().with_tolerance(t);
    match boolean(a.duplicate(), b.duplicate(), operation, options) {
        Ok(result) => result.into_body(),
        Err(error) => panic!("{what}, {operation:?}: {error:?}"),
    }
}

/// All three operations, and the subtraction the other way round.
fn assert_every_result([a, b]: [Body; 2], t: Tolerance, what: &str) {
    let swapped = [b.duplicate(), a.duplicate()];
    let pair = [a, b];
    for operation in OPERATIONS {
        let body = made(&pair, operation, t, what);
        assert_agree(&body, &format!("{what}, {operation:?}"));
    }
    let body = made(&swapped, Operation::Subtraction, t, what);
    assert_agree(&body, &format!("{what}, subtraction swapped"));
}

#[test]
fn boxes_that_overlap_or_miss_measure_the_same_both_ways() {
    assert_every_result(corner_boxes(), tolerance(), "corner boxes");
    // Two shells in the union, and none in the intersection.
    assert_every_result(apart_boxes(), tolerance(), "apart boxes");
    let ids = IdSource::new();
    let bar = boxed(&ids, [0.0; 3], [10.0; 3]);
    let slab = boxed(&ids, [4.0, -1.0, -1.0], [6.0, 11.0, 11.0]);
    // The bar less the slab is two shells, and the slab less the bar is a ring.
    assert_every_result([bar, slab], tolerance(), "bar and slab");
    let ids = IdSource::new();
    let small = boxed(&ids, [1.0; 3], [2.0; 3]);
    let large = boxed(&ids, [0.0; 3], [3.0; 3]);
    let pair = [small, large];
    // The large one less the small one is refused: it would have a cavity.
    for operation in OPERATIONS {
        let body = made(&pair, operation, tolerance(), "nested boxes");
        assert_agree(&body, &format!("nested boxes, {operation:?}"));
    }
}

#[test]
fn cylinders_and_boxes_measure_the_same_both_ways() {
    let ids = IdSource::new();
    let plate = boxed(&ids, [-10.0, -10.0, 0.0], [10.0, 10.0, 4.0]);
    let drill = upright(&ids, 3.0, 8.0, [0.0, 0.0, -2.0]);
    assert_every_result([plate, drill], tolerance(), "drilled plate");

    let ids = IdSource::new();
    let cube = boxed(&ids, [0.0; 3], [8.0; 3]);
    let boss = upright(&ids, 2.0, 8.0, [4.0, 4.0, 4.0 - 8.0 / 3.0]);
    assert_every_result([cube, boss], tolerance(), "boss");

    let ids = IdSource::new();
    let cube = boxed(&ids, [0.0; 3], [8.0; 3]);
    let across = upright(&ids, 2.0, 12.0, [1.0, 4.0, -2.0]);
    assert_every_result([cube, across], tolerance(), "drum across a side face");

    let ids = IdSource::new();
    let cube = boxed(&ids, [0.0; 3], [8.0; 3]);
    let axis = [0.28, 0.0, 0.96];
    let foot = [4.0 - 8.0 * axis[0], 4.0, 4.0 - 8.0 * axis[2]];
    let leaning = drum(&ids, 2.0, 16.0, foot, axis, [0.96, 0.0, -0.28]);
    assert_every_result([cube, leaning], tolerance(), "leaning drum");

    let ids = IdSource::new();
    let first = upright(&ids, 3.0, 10.0, [0.0; 3]);
    let second = upright(&ids, 2.0, 10.0, [2.0, 0.0, 3.0]);
    assert_every_result([first, second], tolerance(), "parallel drums");

    let ids = IdSource::new();
    let thick = upright(&ids, 3.0, 10.0, [0.0; 3]);
    let thin = drum(
        &ids,
        1.0,
        12.0,
        [-6.0, 0.5, 5.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    );
    assert_every_result([thick, thin], tolerance(), "crossing drums");
}

/// A cylinder of radius `r` cut through its middle by the face of a block that
/// leans from the axis, as in `oblique_cuts`.
fn oblique(r: f64, towards: f64, lean: f64) -> [Body; 2] {
    let ids = IdSource::new();
    let cylinder = upright(&ids, r, 3.0 * r, [3.0, 7.0, 2.0]);
    let (sin, cos) = towards.to_radians().sin_cos();
    let (s, c) = lean.sin_cos();
    let normal = [s * cos, s * sin, c];
    let x = [-sin, cos, 0.0];
    let y = [-c * cos, -c * sin, s];
    let foot = [3.0, 7.0, 2.0 + 1.5 * r];
    let corner = [0, 1, 2].map(|i| foot[i] - 5.0 * r * (x[i] + y[i]));
    let place = frame(corner, normal, x, tolerance());
    let block = block([10.0 * r; 3], &place, tolerance()).unwrap().body;
    [cylinder, of_model(&ids, &block)]
}

#[test]
fn oblique_cuts_measure_the_same_both_ways() {
    for (r, towards, lean) in [
        (1.0, 315.0, 0.3),
        (10.0, 135.0, PI / 4.0),
        (1.0, 56.25, 0.3),
        (10.0, 315.0, 0.3),
        (10.0, 56.25, PI / 4.0),
    ] {
        let what = format!("cut of radius {r} towards {towards} leaning {lean}");
        assert_every_result(oblique(r, towards, lean), tolerance(), &what);
    }
}

/// The frame that the moved results are taken to.
fn elsewhere() -> Frame {
    frame(
        [30.0, -20.0, 50.0],
        [1.0, 2.0, 2.0],
        [2.0, 1.0, -2.0],
        tolerance(),
    )
}

#[test]
fn moved_results_measure_the_same_both_ways() {
    let ids = IdSource::new();
    let plate = boxed(&ids, [-10.0, -10.0, 0.0], [10.0, 10.0, 4.0]);
    let drill = upright(&ids, 3.0, 8.0, [0.0, 0.0, -2.0]);
    let cases = [
        ("corner boxes", corner_boxes()),
        ("apart boxes", apart_boxes()),
        ("drilled plate", [plate, drill]),
        ("oblique cut", oblique(1.0, 315.0, 0.3)),
    ];
    let to = RigidTransform::new(elsewhere());
    for (what, pair) in cases {
        for operation in OPERATIONS {
            let mut body = made(&pair, operation, tolerance(), what);
            body.transform(&to, tolerance()).unwrap();
            assert_agree(&body, &format!("{what} moved, {operation:?}"));
        }
    }
}

/// The gaps, in tolerances, on each side of a touch at which the existing tests
/// have a result.
const GAPS: [f64; 6] = [1.0, 65.0 / 64.0, 2.0, 99.0, 100.0, 101.0];

/// An upright cylinder with its seam at `seam` radians.
fn seamed(ids: &IdSource, radius: f64, height: f64, foot: [f64; 3], seam: f64) -> Body {
    let side = [seam.cos(), seam.sin(), 0.0];
    drum(ids, radius, height, foot, [0.0, 0.0, 1.0], side)
}

#[test]
fn results_near_a_tangency_measure_the_same_both_ways() {
    let t = Tolerance::new(T, 1e-11).unwrap();
    for gap in GAPS.into_iter().flat_map(|gap| [gap, -gap]) {
        // A hole whose wall comes near a side face of a box.
        let ids = IdSource::new();
        let cube = boxed_at(&ids, [0.0; 3], [8.0; 3], t);
        let foot = [2.0 + gap * T, 4.0, -2.0];
        let wall = seamed(&ids, 2.0, 12.0, foot, PI);
        assert_every_result([cube, wall], t, &format!("wall at {gap} of a face"));

        // Parallel walls, one inside the other or out. From outside, an overlap
        // of 1 or 65/64 tolerances is refused.
        for (distance, r) in [(5.0, 2.0), (1.5, 1.5)] {
            if distance > 3.0 && (gap == -1.0 || gap == -65.0 / 64.0) {
                continue;
            }
            let ids = IdSource::new();
            let first = seamed(&ids, 3.0, 10.0, [0.0; 3], 2.0);
            let foot = [distance + gap * T, 0.0, 3.0];
            let second = seamed(&ids, r, 10.0, foot, 3.0);
            let what = format!("walls {distance} and {gap} apart");
            assert_every_result([first, second], t, &what);
        }
    }
}
