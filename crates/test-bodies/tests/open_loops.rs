//! The oracle closes a loop whose p-curves do not meet in (u, v) by the
//! straight segment from each p-curve's end to the next one's start, and takes
//! a step of a whole turn round a closed surface as no gap. Written before the
//! code, and apart from the same tests of `topology`.

use geometry::{
    Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Torus, Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsSurface};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;
use test_bodies::measure::face_integral;
use topology::{Body, Corner, EdgeGeometry, FaceGeometry, Handle, IdSource};

const GAP: f64 = 1.0 / 1024.0;

type Shape = Arc<dyn Surface + Send + Sync>;
type Side = [[f64; 2]; 2];

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn world() -> Frame {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let up = Vector3::new(0.0, 0.0, 1.0);
    let right = Vector3::new(1.0, 0.0, 0.0);
    Frame::new(origin, up, right, tolerance()).unwrap()
}

/// The plane `z = 0` with `u` and `v` for `x` and `y`, over `[0, 1]`.
fn square() -> Shape {
    let range = ParameterRange::new(0.0, 1.0).unwrap();
    Arc::new(Plane::new(world(), range, range, tolerance()).unwrap())
}

/// The area of the one face bounded by `sides`, in order.
fn area(surface: &Shape, sides: &[Side]) -> f64 {
    let on = |[u, v]: [f64; 2]| surface.evaluate(u, v).unwrap();
    let edge = |i: usize| {
        let [a, b] = sides[i];
        let range = ParameterRange::new(0.0, 1.0).unwrap();
        let step = Vector2::new(b[0] - a[0], b[1] - a[1]);
        let pcurve = Arc::new(Line2::new(Point2::new(a[0], a[1]), step, range).unwrap());
        // The oracle reads the p-curves alone, so any curve will do.
        let ends = [
            Point3::new(i as f64, 0.0, 0.0),
            Point3::new(i as f64, 1.0, 0.0),
        ];
        EdgeGeometry {
            curve: Arc::new(Line::between(ends[0], ends[1], tolerance()).unwrap()),
            along: pcurve.clone(),
            against: pcurve,
        }
    };
    let last = sides.len() - 1;
    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(on(sides[0][0]), surface.clone())
        .unwrap();
    let first = body
        .make_edge_vertex(Corner::LoneVertex(bound), on(sides[1][0]), edge(0))
        .unwrap();
    let twin = |body: &Body, h: Handle<_>| body.halfedges().get(h).unwrap().twin();
    let mut corner = Corner::Before(twin(&body, first));
    for i in 1..last {
        let made = body
            .make_edge_vertex(corner, on(sides[i + 1][0]), edge(i))
            .unwrap();
        corner = Corner::Before(twin(&body, made));
    }
    let front = FaceGeometry {
        surface: surface.clone(),
        pcurves: (0..last).map(|i| edge(i).along).collect(),
    };
    body.make_edge_face(corner, Corner::Before(first), edge(last), Some(front))
        .unwrap();
    let bound = body.halfedges().get(first).unwrap().parent_loop().unwrap();
    let face = body.loops().get(bound).unwrap().face();
    face_integral(&body, face, &|_, normal| normal.length()).unwrap()
}

fn assert_near(found: f64, exact: f64, what: &str) {
    assert!((found - exact).abs() < 1e-9, "{what}: {found}, not {exact}");
}

/// The square with the side up `u = 1` starting `step` over the end of the
/// bottom one.
fn stepped(step: f64) -> [Side; 4] {
    [
        [[0.0, 0.0], [1.0, 0.0]],
        [[1.0, step], [1.0, 1.0]],
        [[1.0, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [0.0, 0.0]],
    ]
}

#[test]
fn an_open_join_is_closed_by_a_straight_segment() {
    for step in [GAP, 0.25, 0.5, 0.5_f64.next_up(), 0.75] {
        assert_near(area(&square(), &stepped(step)), 1.0, &format!("{step}"));
    }
    let slant = [
        [[0.0, 0.0], [0.75, 0.0]],
        [[1.0, 0.25], [1.0, 1.0]],
        [[1.0, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [0.0, 0.0]],
    ];
    assert_near(area(&square(), &slant), 0.96875, "slant");
}

/// A strip in `u` whose far end is `end` from its near end, as the middle is 1
/// from it.
fn folded(end: f64) -> Shape {
    let points: Vec<_> = [0.0, 1.0, end]
        .iter()
        .flat_map(|&x| [Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.0)])
        .collect();
    let knots = |inside: &[f64]| {
        let all = [&[0.0, 0.0], inside, &[1.0, 1.0]].concat();
        KnotVector::new(1, all).unwrap()
    };
    let weights = vec![1.0; points.len()];
    Arc::new(NurbsSurface::new(knots(&[0.5]), knots(&[]), points, weights).unwrap())
}

#[test]
fn a_surface_is_closed_round_if_its_ends_are_within_a_1024th_of_its_middle() {
    let limit = 1.0_f64 / 1024.0;
    let sides = [
        [[0.0, 0.0], [1.0, 0.0]],
        [[0.0, 0.25], [0.5, 1.0]],
        [[0.5, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [0.0, 0.0]],
    ];
    for end in [limit.next_down(), limit, limit.next_up()] {
        // The step in v is taken where the first side ends if the surface is
        // closed round, and across the whole of it if not.
        let step = if end <= limit {
            2.0 - end
        } else {
            1.0 - end / 4.0
        };
        let exact = 0.375 + 0.25 * step;
        assert_near(area(&folded(end), &sides), exact, &format!("{end}"));
    }
}

#[test]
fn a_step_of_a_turn_round_a_torus_is_no_gap_and_what_is_left_of_it_is() {
    let turn = ParameterRange::FULL_TURN;
    let torus: Shape = Arc::new(Torus::new(world(), 3.0, 1.0, turn, turn, tolerance()).unwrap());
    for gap in [0.0, GAP, 0.25] {
        // Between u = 0 and the loop round the tube, where u is 1 up to
        // `v = gap`, 2 at π and 1 again at a full turn.
        let sides = [[[1.0, gap], [2.0, PI]], [[2.0, PI], [1.0, TAU]]];
        let rest = PI - gap;
        let level = 3.0 * gap + gap.sin();
        let rising = (3.0 * rest * rest / 2.0 + 1.0 - rest * gap.sin() + gap.cos()) / rest;
        let falling = 3.0 * PI / 2.0 + 2.0 / PI;
        let exact = 12.0 * PI - level - rising - falling;
        assert_near(area(&torus, &sides), exact, &format!("gap {gap}"));
    }
}

#[test]
fn the_missing_side_of_a_collapsed_end_is_closed() {
    // The triangle (u, v (1 - u)), whose side u = 1 is one point.
    let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 0.0]];
    let points = points.map(|[x, y]| Point3::new(x, y, 0.0));
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let surface = NurbsSurface::new(knots(), knots(), points.to_vec(), vec![1.0; 4]);
    let sides = [
        [[0.0, 0.0], [1.0, 0.0]],
        [[1.0, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [0.0, 0.0]],
    ];
    let surface: Shape = Arc::new(surface.unwrap());
    assert_near(area(&surface, &sides), 0.5, "collapsed");
}

#[test]
fn a_slanting_join_across_a_v_break_is_cut_there() {
    // (u, y(v)), where y has slope 1/2 up to v = 1/2 and 3/2 after it.
    let points = [0.0, 1.0].map(|u| [(0.0, 0.0), (0.25, 0.5), (1.0, 1.0)].map(|(y, _)| (u, y)));
    let points: Vec<_> = points
        .concat()
        .iter()
        .map(|&(u, y)| Point3::new(u, y, 0.0))
        .collect();
    let knots = |inside: &[f64]| {
        let all = [&[0.0, 0.0], inside, &[1.0, 1.0]].concat();
        KnotVector::new(1, all).unwrap()
    };
    let weights = vec![1.0; points.len()];
    let surface = NurbsSurface::new(knots(&[]), knots(&[0.5]), points, weights);
    let surface: Shape = Arc::new(surface.unwrap());
    for top in [0.5001, 0.9] {
        let sides = [
            [[0.0, 0.0], [0.5, 0.0]],
            [[1.0, top], [1.0, 1.0]],
            [[1.0, 1.0], [0.0, 1.0]],
            [[0.0, 1.0], [0.0, 0.0]],
        ];
        let over = top - 0.5;
        let below = 0.0625 + 0.25 * over + 0.75 * over * over;
        assert_near(
            area(&surface, &sides),
            1.0 - 0.5 * below / top,
            &format!("{top}"),
        );
    }
}

/// The corners of the section of a tube, whose four sides differ in length.
const SECTION: [[f64; 2]; 5] = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.5], [0.0, 0.0]];

/// A tube of height 1, closed round in `u`, a side of `SECTION` in each quarter.
fn tube() -> Shape {
    let points: Vec<_> = SECTION
        .iter()
        .flat_map(|&[x, y]| [Point3::new(x, y, 0.0), Point3::new(x, y, 1.0)])
        .collect();
    let knots = |inside: &[f64]| {
        let all = [&[0.0, 0.0], inside, &[1.0, 1.0]].concat();
        KnotVector::new(1, all).unwrap()
    };
    let weights = vec![1.0; points.len()];
    let surface = NurbsSurface::new(knots(&[0.25, 0.5, 0.75]), knots(&[]), points, weights);
    Arc::new(surface.unwrap())
}

/// The mean over `[a, b]` of the area of the tube from `u = 0` to `u`, which
/// goes on round it past the domain: by the midpoints of fine steps, which are
/// exact where the area is linear, between its bends.
fn mean_area(a: f64, b: f64) -> f64 {
    let length = |k: usize| {
        let (p, q) = (SECTION[k], SECTION[k + 1]);
        (q[0] - p[0]).hypot(q[1] - p[1])
    };
    let area = |u: f64| -> f64 {
        let along = 4.0 * u;
        (-8..8)
            .map(|k: i32| {
                let part = (along.min(f64::from(k + 1)) - f64::from(k)).max(0.0);
                let before = (f64::from(k + 1) - along.max(f64::from(k))).max(0.0);
                let side = length(k.rem_euclid(4) as usize);
                if k >= 0 { part * side } else { -before * side }
            })
            .sum()
    };
    let (low, high) = (a.min(b), a.max(b));
    let mut cuts = vec![low, high];
    cuts.extend(
        (-8..8)
            .map(|k| f64::from(k) / 4.0)
            .filter(|&c| c > low && c < high),
    );
    cuts.sort_by(f64::total_cmp);
    let parts = cuts.windows(2);
    let sum: f64 = parts
        .map(|w| (w[1] - w[0]) * area((w[0] + w[1]) / 2.0))
        .sum();
    sum / (high - low)
}

#[test]
fn a_join_across_the_seam_is_integrated_round_the_surface() {
    for to in [0.125, 0.3125, 0.3749, 1e-4, 0.8751 - 0.75] {
        let sides = [[[0.25, 0.0], [0.875, 0.0]], [[to, 0.5], [0.25, 0.0]]];
        let exact = 0.5 * (mean_area(0.875, to + 1.0) - mean_area(to, 0.25));
        assert_near(area(&tube(), &sides), exact, &format!("to {to}"));
    }
}

#[test]
fn a_step_of_half_a_turn_is_taken_as_it_is_and_a_longer_one_the_other_way() {
    let half = 0.5_f64;
    for step in [0.375, half, half.next_up()] {
        let to = 0.25 + step;
        let sides = [[[0.125, 0.0], [0.25, 0.0]], [[to, 0.5], [0.125, 0.0]]];
        let end = if step <= half { to } else { to - 1.0 };
        let exact = 0.5 * (mean_area(0.25, end) - mean_area(to, 0.125));
        assert_near(area(&tube(), &sides), exact, &format!("step {step}"));
    }
}
