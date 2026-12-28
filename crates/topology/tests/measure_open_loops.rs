//! A loop whose p-curves do not meet in (u, v) is measured as closed by the
//! straight segment from each p-curve's end to the next one's start. A step of
//! a whole turn round a closed surface is not a gap. Written before the code.
//!
//! The areas are worked out by hand, on faces that are flat or on a torus.

use crate::area_u_breaks::{
    HEIGHT, Pieces, Shape, assert_measures, flat, options, polygon, sheet, spline,
};
use crate::collapsed_bodies::{Pcurve, clamped, path, tol};
use geometry::{Frame, ParameterRange, Point3, Torus, Vector3};
use nurbs::NurbsSurface;
use rcad_topology::{Body, MeasureError};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

/// 2^-10, a gap of one tolerance of the near misses in a boolean.
const GAP: f64 = 1.0 / 1024.0;

/// The unit square, at `HEIGHT`, with `u` and `v` for `x` and `y`.
fn square() -> Shape {
    flat(&Pieces::linear(&[]), &Pieces::linear(&[]))
}

/// A side between each two corners of each chain, and none from the end of one
/// chain to the start of the next.
fn open_polygon(chains: &[&[[f64; 2]]]) -> Vec<Pcurve> {
    let sides = |chain: &&[[f64; 2]]| {
        let ends = chain.windows(2);
        ends.map(|w| path(w[0], w[1])).collect::<Vec<_>>()
    };
    chains.iter().flat_map(sides).collect()
}

fn assert_area_of(sides: &[Pcurve], area: f64, what: &str) {
    let (body, _) = sheet(&square(), sides);
    assert_measures(&body, 1e-12, [area, area * HEIGHT / 3.0], what);
}

#[test]
fn a_join_open_in_v_is_closed_by_a_straight_segment() {
    // The right side starts above the end of the bottom one, or below it.
    for (bottom, right) in [(0.0, GAP), (GAP, 0.0)] {
        let sides = open_polygon(&[
            &[[0.0, bottom], [1.0, bottom]],
            &[[1.0, right], [1.0, 1.0], [0.0, 1.0], [0.0, bottom]],
        ]);
        assert_area_of(&sides, 1.0 - bottom, &format!("{bottom} to {right}"));
    }
}

#[test]
fn a_slanting_open_join_is_closed_by_a_straight_segment() {
    let sides = open_polygon(&[
        &[[0.0, 0.0], [0.75, 0.0]],
        &[[1.0, 0.25], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
    ]);
    assert_area_of(&sides, 1.0 - 0.25 * 0.25 / 2.0, "slant");
}

#[test]
fn the_join_from_the_last_side_to_the_first_is_closed_too() {
    let sides = open_polygon(&[&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.25]]]);
    assert_area_of(&sides, 1.0, "last join");
}

#[test]
fn a_step_of_more_than_half_an_open_surface_is_a_gap() {
    for step in [0.5, 0.5_f64.next_up(), 0.75] {
        let sides = open_polygon(&[
            &[[0.0, 0.0], [1.0, 0.0]],
            &[[1.0, step], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
        ]);
        assert_area_of(&sides, 1.0, &format!("step {step}"));
    }
}

/// A strip in `u` whose far end is `end` from its near end, as the middle is 1
/// from it: closed round if `end` is next to nothing.
fn folded(end: f64) -> Shape {
    let points: Vec<_> = [0.0, 1.0, end]
        .iter()
        .flat_map(|&x| [Point3::new(x, 0.0, HEIGHT), Point3::new(x, 1.0, HEIGHT)])
        .collect();
    let weights = vec![1.0; points.len()];
    let surface = NurbsSurface::new(clamped(1, &[0.5]), clamped(1, &[]), points, weights);
    Arc::new(surface.unwrap())
}

#[test]
fn a_surface_is_closed_round_if_its_ends_are_within_a_1024th_of_its_middle() {
    let limit = 1.0_f64 / 1024.0;
    for end in [limit.next_down(), limit, limit.next_up()] {
        // A whole turn in u and a step in v from the first side to the second.
        let sides = open_polygon(&[
            &[[0.0, 0.0], [1.0, 0.0]],
            &[[0.0, 0.25], [0.5, 1.0], [0.0, 1.0], [0.0, 0.0]],
        ]);
        let (body, _) = sheet(&folded(end), &sides);
        let (face, _) = body.faces().iter().next().unwrap();
        // F(u) is the length covered up to u: 2u, then 1 + 2(1 - end)(u - 1/2).
        let whole = 2.0 - end;
        let mean = 1.0 - end / 4.0;
        let second = 0.75 * 0.5;
        // Round the surface, the step in v is taken where the first side ends.
        let step = if end <= limit { whole } else { mean };
        let exact = second + 0.25 * step;
        let measured = body.face_area(face, &options(1e-12)).unwrap();
        assert!(
            (measured.value() - exact).abs() <= measured.error(),
            "end {end}: {measured:?}, exact {exact}"
        );
    }
}

/// A face of a torus between `u = u0` and the loop that winds once round the
/// tube by the sides given.
fn wound(sides: &[Pcurve]) -> Body {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let turn = ParameterRange::FULL_TURN;
    let torus = Torus::new(frame, 3.0, 1.0, turn, turn, tol()).unwrap();
    sheet(&(Arc::new(torus) as Shape), sides).0
}

fn assert_wound(sides: &[Pcurve], exact: f64) {
    let body = wound(sides);
    let (face, _) = body.faces().iter().next().unwrap();
    let measured = body.face_area(face, &options(1e-9)).unwrap();
    assert!(
        (measured.value() - exact).abs() <= measured.error(),
        "{measured:?}, exact {exact}"
    );
}

/// The integral of `(3 + cos v) (u(v) - 2)` round the tube, where `u` is 1 at
/// 0 up to `v = gap`, rises to 2 at π and falls back to 1 at a full turn.
fn wound_area(gap: f64) -> f64 {
    let rest = PI - gap;
    let level = 3.0 * gap + gap.sin();
    let rising = (3.0 * rest * rest / 2.0 + 1.0 - rest * gap.sin() + gap.cos()) / rest;
    let falling = 3.0 * PI / 2.0 + 2.0 / PI;
    -(level + rising + falling)
}

#[test]
fn a_loop_round_a_closed_surface_takes_no_segment_across_it() {
    // The loop starts at the second side given, so its first u is 2, and a
    // segment back across the turn would count.
    let sides = [path([1.0, 0.0], [2.0, PI]), path([2.0, PI], [1.0, TAU])];
    assert_wound(&sides, wound_area(0.0));
}

#[test]
fn a_gap_at_the_turn_of_a_closed_surface_is_closed_across_it() {
    for gap in [GAP, 0.25] {
        let sides = [path([1.0, gap], [2.0, PI]), path([2.0, PI], [1.0, TAU])];
        assert_wound(&sides, wound_area(gap));
    }
}

#[test]
fn a_gap_of_a_1024th_of_the_surface_or_so_is_closed_as_closely() {
    // Short in v, but far longer than rounding.
    let short = TAU / 1024.0;
    for gap in [short.next_down(), short, short.next_up()] {
        let sides = [path([1.0, gap], [2.0, PI]), path([2.0, PI], [1.0, TAU])];
        assert_wound(&sides, wound_area(gap));
    }
}

#[test]
fn a_spline_side_that_stops_short_is_closed() {
    let mut sides = polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    sides[1] = spline(1, &[], &[[1.0, 0.0], [1.0, 1.0 - GAP]]);
    assert_area_of(&sides, 1.0, "short");
}

#[test]
fn the_sign_of_a_shell_is_still_taken_along_the_p_curves_as_given() {
    // Two flat faces one apart, the back one open: it holds 1/4 less than 1/3.
    let behind: Shape = {
        let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]]
            .map(|[x, y]| Point3::new(x, y, HEIGHT - 1.0));
        let surface = NurbsSurface::new(
            clamped(1, &[]),
            clamped(1, &[]),
            points.to_vec(),
            vec![1.0; 4],
        );
        Arc::new(surface.unwrap())
    };
    let front = polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let open = open_polygon(&[
        &[[0.0, 0.0], [1.0, 0.0]],
        &[[1.0, 0.25], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
    ]);
    let body = crate::area_u_breaks::between((&square(), &front), (&behind, &open)).0;
    let closed = body.volume(&options(1e-12)).unwrap();
    assert!((closed.value().abs() - 1.0 / 3.0).abs() <= closed.error());
    let (shell, _) = body.shells().iter().next().unwrap();
    let measured = match body.signed_shell_volume(shell) {
        Ok(measured) | Err(MeasureError::ErrorNotReached(measured)) => measured,
        Err(other) => panic!("{other:?}"),
    };
    assert!((measured.value().abs() - 0.25).abs() < 1e-9, "{measured:?}");
}

#[test]
fn the_missing_side_of_a_collapsed_end_is_closed_though_its_points_are_one() {
    // The triangle (u, v (1 - u)), whose side u = 1 is one point. The loop
    // steps the whole of v there, and the surface is not closed round in v.
    let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 0.0]];
    let points = points.map(|[x, y]| Point3::new(x, y, HEIGHT));
    let surface = NurbsSurface::new(
        clamped(1, &[]),
        clamped(1, &[]),
        points.to_vec(),
        vec![1.0; 4],
    );
    let sides = open_polygon(&[
        &[[0.0, 0.0], [1.0, 0.0]],
        &[[1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
    ]);
    let (body, _) = sheet(&(Arc::new(surface.unwrap()) as Shape), &sides);
    let (face, _) = body.faces().iter().next().unwrap();
    let measured = body.face_area(face, &options(1e-12)).unwrap();
    assert!(
        (measured.value() - 0.5).abs() <= measured.error(),
        "{measured:?}"
    );
}

#[test]
fn a_slanting_join_at_any_corner_is_closed() {
    // Wherever the loop starts, one of these is the join from its last side to
    // its first.
    let round = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let quarter = |a: [f64; 2], b: [f64; 2]| [0, 1].map(|k| a[k] + 0.25 * (b[k] - a[k]));
    for cut in 0..4 {
        let corner = |i: usize| round[(cut + i) % 4];
        let chain = [
            quarter(corner(0), corner(1)),
            corner(1),
            corner(2),
            corner(3),
            quarter(corner(0), corner(3)),
        ];
        assert_area_of(&open_polygon(&[&chain]), 0.96875, &format!("corner {cut}"));
    }
}

/// A face of a torus 1000 mm from the origin, where its volume changes with `u`.
fn far_torus(sides: &[Pcurve]) -> Body {
    let frame = Frame::new(
        Point3::new(1000.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let turn = ParameterRange::FULL_TURN;
    let torus = Torus::new(frame, 3.0, 1.0, turn, turn, tol()).unwrap();
    sheet(&(Arc::new(torus) as Shape), sides).0
}

#[test]
fn a_join_long_in_u_is_closed_as_closely_as_a_side() {
    // Short in v, where that does not bound what two points miss. The
    // last three are steps of the size of rounding in both.
    let tiny = TAU / f64::from(1 << 30);
    let cases = [
        (-3.0, 1e-3),
        (-3.0, TAU / 1024.0),
        (-1.0, 1e-5),
        // Long in u, and of the size of rounding in v alone.
        (-3.0, tiny),
        (tiny, tiny.next_down()),
        (tiny, tiny),
        (tiny, tiny.next_up()),
    ];
    for (du, dv) in cases {
        let (from, to) = ([4.0, 1.0], [4.0 + du, 1.0 + dv]);
        let first = path([0.5, 1.0], from);
        let rest = [path(to, [0.5, 4.0]), path([0.5, 4.0], [0.5, 1.0])];
        let volume = |sides: &[Pcurve]| {
            let body = far_torus(sides);
            let (face, _) = body.faces().iter().next().unwrap();
            body.face_volume(face, &options(1e-8)).unwrap()
        };
        let open = volume(&[first.clone(), rest[0].clone(), rest[1].clone()]);
        let closed = volume(&[first, path(from, to), rest[0].clone(), rest[1].clone()]);
        assert!(
            (open.value() - closed.value()).abs() <= open.error() + closed.error(),
            "{du}, {dv}: {open:?}, with a side {closed:?}"
        );
    }
}

/// The corners of the section of a tube, whose four sides differ in length.
const SECTION: [[f64; 2]; 5] = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.5], [0.0, 0.0]];

/// A tube of height 1, closed round in `u`, with a side of `SECTION` in each
/// quarter of it.
fn tube() -> Shape {
    let points: Vec<_> = SECTION
        .iter()
        .flat_map(|&[x, y]| [Point3::new(x, y, 0.0), Point3::new(x, y, 1.0)])
        .collect();
    let knots = clamped(1, &[0.25, 0.5, 0.75]);
    let weights = vec![1.0; points.len()];
    Arc::new(NurbsSurface::new(knots, clamped(1, &[]), points, weights).unwrap())
}

/// The mean over `[a, b]` of the area of the tube between `u = 0` and `u`,
/// which goes on round it past either end of the domain.
fn mean_area(a: f64, b: f64) -> f64 {
    let lengths = [0, 1, 2, 3].map(|k| {
        let (p, q) = (SECTION[k], SECTION[k + 1]);
        (q[0] - p[0]).hypot(q[1] - p[1])
    });
    let area = |u: f64| {
        let turns = u.floor();
        let quarters = (u - turns) * 4.0;
        let whole = (quarters.floor() as usize).min(3);
        let before: f64 = lengths[..whole].iter().sum();
        let all: f64 = lengths.iter().sum();
        turns * all + before + (quarters - whole as f64) * lengths[whole]
    };
    let (low, high) = (a.min(b), a.max(b));
    let breaks = (-8..8).map(|k| f64::from(k) * 0.25);
    let mut cuts = vec![low];
    cuts.extend(breaks.filter(|&c| c > low && c < high));
    cuts.push(high);
    let parts = cuts.windows(2);
    let sum: f64 = parts
        .map(|w| (w[1] - w[0]) * area((w[0] + w[1]) / 2.0))
        .sum();
    sum / (high - low)
}

fn assert_tube(sides: &[Pcurve], exact: f64, what: &str) {
    let (body, _) = sheet(&tube(), sides);
    let (face, _) = body.faces().iter().next().unwrap();
    let measured = body.face_area(face, &options(1e-12));
    let measured = measured.unwrap_or_else(|e| panic!("{what}: {e:?}, exact {exact}"));
    assert!(
        (measured.value() - exact).abs() <= measured.error(),
        "{what}: {measured:?}, exact {exact}"
    );
}

#[test]
fn a_join_across_the_seam_is_integrated_round_the_surface() {
    // From u = 0.875 the short way to `to`, past the seam, where the area
    // element jumps, and for the second and third past a break after it.
    for to in [0.125, 0.3125, 0.3749, 1e-4, 0.8751 - 0.75] {
        let sides = open_polygon(&[&[[0.25, 0.0], [0.875, 0.0]], &[[to, 0.5], [0.25, 0.0]]]);
        let exact = 0.5 * (mean_area(0.875, to + 1.0) - mean_area(to, 0.25));
        // The loop goes once round, so it does not matter where `u` starts.
        assert_tube(&sides, exact, &format!("to {to}"));
    }
}

#[test]
fn a_step_of_half_a_turn_is_taken_as_it_is_and_a_longer_one_the_other_way() {
    let half = 0.5_f64;
    for step in [0.375, half, half.next_up()] {
        let to = 0.25 + step;
        let sides = open_polygon(&[&[[0.125, 0.0], [0.25, 0.0]], &[[to, 0.5], [0.125, 0.0]]]);
        let end = if step <= half { to } else { to - 1.0 };
        let exact = 0.5 * (mean_area(0.25, end) - mean_area(to, 0.125));
        assert_tube(&sides, exact, &format!("step {step}"));
    }
}

#[test]
fn a_slanting_join_across_a_v_break_is_cut_there() {
    // (u, y(v)), where y has another slope on each side of v = 1/2.
    let surface = flat(&Pieces::linear(&[]), &Pieces::linear(&[[0.5, 0.25]]));
    for top in [0.5001, 0.9] {
        let sides = open_polygon(&[
            &[[0.0, 0.0], [0.5, 0.0]],
            &[[1.0, top], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
        ]);
        let over = top - 0.5;
        // The integral of y from 0 to `top`.
        let below = 0.0625 + 0.25 * over + 0.75 * over * over;
        let area = 1.0 - 0.5 * below / top;
        let (body, _) = sheet(&surface, &sides);
        assert_measures(
            &body,
            1e-12,
            [area, area * HEIGHT / 3.0],
            &format!("to {top}"),
        );
    }
}
