//! Lofts of sections made of several segments (part c): a joint whose gap is
//! under the linear tolerance is snapped, the earlier segment's end winning,
//! so neighbouring surfaces share their boundary bit for bit; a closed section
//! does the same at its seam (last segment's end to segment 0's start).
//!
//! `Loft::sections` holds the snapped curves, and the segment that moved is
//! still met within the gap plus rounding, because moving one control point of
//! a (positively weighted) spline by `g` moves no point of the curve by more
//! than `g`.
//!
//! Bitwise equality is asserted where one side is a copy of the other (the
//! snapped point is the earlier segment's point) or where both columns are
//! interpolated from identical rows, parameters and knots.

use crate::common;

use common::*;
use fit::Parameterization;
use geometry::Point3;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_construct::{CompatibleCurve, Loft, LoftOptions, loft, make_compatible};

fn run(sections: &[Vec<NurbsCurve>]) -> Loft {
    loft(sections, LoftOptions::default(), tolerance()).unwrap()
}

fn bits(q: Point3) -> [u64; 3] {
    [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]
}

fn last_point(c: &NurbsCurve) -> Point3 {
    *c.control_points().last().unwrap()
}

fn first_point(c: &NurbsCurve) -> Point3 {
    c.control_points()[0]
}

/// The distance as fit and the loft take it.
fn distance(a: Point3, b: Point3) -> f64 {
    (b.x - a.x).hypot(b.y - a.y).hypot(b.z - a.z)
}

fn size_of_sections(sections: &[Vec<NurbsCurve>]) -> f64 {
    let all: Vec<&NurbsCurve> = sections.iter().flatten().collect();
    size_of(&all)
}

fn column(s: &NurbsSurface, i: usize) -> (Vec<[u64; 3]>, Vec<u64>) {
    let nv = s.v_knots().control_point_count();
    (
        (0..nv)
            .map(|j| bits(s.control_points()[i * nv + j]))
            .collect(),
        (0..nv).map(|j| s.weights()[i * nv + j].to_bits()).collect(),
    )
}

fn last_column(s: &NurbsSurface) -> (Vec<[u64; 3]>, Vec<u64>) {
    column(s, s.u_knots().control_point_count() - 1)
}

fn point_of(input: &NurbsCurve, cc: &CompatibleCurve, u: f64) -> Point3 {
    if cc.map.from == cc.map.to {
        return input.point_at(u).unwrap();
    }
    let (a, b) = (cc.map.from.start(), cc.map.from.end());
    let (c, d) = (cc.map.to.start(), cc.map.to.end());
    let x = if u == c {
        a
    } else if u == d {
        b
    } else {
        a + (u - c) * ((b - a) / (d - c))
    };
    input.point_at(x.clamp(a, b)).unwrap()
}

/// `S_s(u, t_k)` against `reference(k)` at 33 `u`: the gap at most `allowed(k)`.
#[track_caller]
fn assert_close_to(
    l: &Loft,
    segment: usize,
    reference: impl Fn(usize, &CompatibleCurve, f64) -> Point3,
    allowed: impl Fn(usize, &CompatibleCurve) -> f64,
    what: &str,
) {
    let surface = &l.pieces()[0].surfaces[segment];
    let dom = surface.u_domain();
    for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
        let cc = &l.pieces()[0].sections[k][segment];
        for u in spaced(dom.start(), dom.end(), 32) {
            let gap = (surface.point_at(u, *t).unwrap() - reference(k, cc, u)).length();
            assert!(
                gap <= allowed(k, cc),
                "{what}: segment {segment}, section {k}, u {u}: gap {gap:e} over {:e}",
                allowed(k, cc)
            );
        }
    }
}

/// The largest control-point distance per pair, as the loft takes it, from
/// the curves the loft holds.
fn section_distances(l: &Loft) -> Vec<f64> {
    (0..l.pieces()[0].sections.len() - 1)
        .map(|k| {
            let mut largest = 0.0f64;
            for s in 0..l.pieces()[0].sections[0].len() {
                let a = l.pieces()[0].sections[k][s].curve.control_points();
                let b = l.pieces()[0].sections[k + 1][s].curve.control_points();
                for (x, y) in a.iter().zip(b) {
                    largest = largest.max(distance(*x, *y));
                }
            }
            largest
        })
        .collect()
}

// ---- an open pair of segments, each joint off by a fraction of the tolerance ----

/// Fractions of the linear tolerance, by section. Section 0 is joined bit for
/// bit; the others are not, and all are under the tolerance.
const OPEN_FRACTIONS: [f64; 4] = [0.0, 0.2, 0.5, 0.8];

/// Section `k`: a quadratic `A -> B`, then a line starting `g_k` from `B`
/// (in the direction `(0.6, 0.8, 0)`).
fn open_section(k: usize) -> Vec<NurbsCurve> {
    let (s, h) = (1.0 + 0.5 * k as f64, k as f64);
    let g = OPEN_FRACTIONS[k] * tolerance().linear();
    let a = p(0.0, 0.0, h);
    let m = p(1.5 * s, -s, h + 1.0);
    let b = p(2.0 * s, s, h + 0.5);
    let start = p(b.x + 0.6 * g, b.y + 0.8 * g, b.z);
    let c = p(3.0 * s, 3.5 * s, 1.5 * h);
    vec![
        spline_curve(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![a, m, b],
            vec![1.0, 0.8, 1.0],
        ),
        line_curve(start, c, 0.0, 2.0),
    ]
}

fn open_sections() -> Vec<Vec<NurbsCurve>> {
    (0..4).map(open_section).collect()
}

/// The gap of joint 0 of section `k`, from the input curves.
fn open_gap(sections: &[Vec<NurbsCurve>], k: usize) -> f64 {
    distance(last_point(&sections[k][0]), first_point(&sections[k][1]))
}

#[test]
fn the_inputs_are_under_the_tolerance_and_not_all_joined() {
    // The premise of the tests below.
    let sections = open_sections();
    let gaps: Vec<f64> = (0..4).map(|k| open_gap(&sections, k)).collect();
    assert_eq!(gaps[0], 0.0);
    assert!(
        gaps[1..]
            .iter()
            .all(|&g| g > 0.0 && g < tolerance().linear())
    );
}

#[test]
fn a_joint_under_the_tolerance_is_snapped_so_neighbours_share_their_boundary_bit_for_bit() {
    let l = run(&open_sections());
    assert_eq!(l.pieces()[0].surfaces.len(), 2);
    // Both columns are interpolated from identical rows once the first point
    // of segment 1 is the last of segment 0 (weights are 1 at both ends).
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[0]),
        column(&l.pieces()[0].surfaces[1], 0)
    );
    assert_bits_eq(
        l.pieces()[0].surfaces[0].v_knots().as_slice(),
        l.pieces()[0].surfaces[1].v_knots().as_slice(),
        "v knots",
    );
}

#[test]
fn the_sections_hold_the_snapped_curves() {
    let sections = open_sections();
    let l = run(&sections);
    let tol = tolerance();
    let size = size_of_sections(&sections);
    let first_col: Vec<NurbsCurve> = sections.iter().map(|r| r[0].clone()).collect();
    let second_col: Vec<NurbsCurve> = sections.iter().map(|r| r[1].clone()).collect();
    let before0 = make_compatible(&first_col, tol).unwrap();
    let before1 = make_compatible(&second_col, tol).unwrap();
    for k in 0..4 {
        let (a, b) = (&l.pieces()[0].sections[k][0], &l.pieces()[0].sections[k][1]);
        // The earlier segment is untouched, in every field.
        assert_eq!(a, &before0[k], "section {k}, segment 0");
        // The later one starts where the earlier ends, bit for bit...
        assert_eq!(
            bits(first_point(&b.curve)),
            bits(last_point(&a.curve)),
            "section {k}"
        );
        // ...and is otherwise what make_compatible returned.
        let (got, was) = (&b.curve, &before1[k].curve);
        assert_eq!(got.degree(), was.degree());
        assert_bits_eq(got.knots().as_slice(), was.knots().as_slice(), "knots");
        assert_bits_eq(got.weights(), was.weights(), "weights");
        assert_eq!(
            got.control_points()[1..]
                .iter()
                .map(|q| bits(*q))
                .collect::<Vec<_>>(),
            was.control_points()[1..]
                .iter()
                .map(|q| bits(*q))
                .collect::<Vec<_>>(),
            "section {k}: points after the first"
        );
        assert_eq!(b.map, before1[k].map);
        assert_eq!(b.bound, before1[k].bound);
        // The first point moved by the gap (and not at all when joined).
        let moved = distance(first_point(was), first_point(got));
        assert!(
            (moved - open_gap(&sections, k)).abs() <= 1e-12 * size,
            "section {k}: moved {moved:e}"
        );
        if k == 0 {
            assert_eq!(bits(first_point(got)), bits(first_point(was)));
        }
    }
}

#[test]
fn the_segment_that_moved_is_met_within_the_gap_and_the_other_exactly() {
    let sections = open_sections();
    let l = run(&sections);
    let size = size_of_sections(&sections);
    // Segment 0 did not move.
    assert_close_to(
        &l,
        0,
        |k, cc, u| point_of(&sections[k][0], cc, u),
        |_, cc| 1e-12 * size + cc.bound,
        "unmoved vs input",
    );
    // Segment 1 moved its first control point by gap_k, which moves no point
    // of the curve by more than that.
    assert_close_to(
        &l,
        1,
        |k, cc, u| point_of(&sections[k][1], cc, u),
        |k, cc| open_gap(&sections, k) + 1e-12 * size + cc.bound,
        "moved vs input",
    );
    // And it is met, to rounding, as the curve the loft holds.
    assert_close_to(
        &l,
        1,
        |_, cc, u| cc.curve.point_at(u).unwrap(),
        |_, _| 1e-12 * size,
        "moved vs snapped",
    );
}

#[test]
fn the_parameters_come_from_the_snapped_sections() {
    let l = run(&open_sections());
    let want = Parameterization::CENTRIPETAL
        .parameters_from_distances(&section_distances(&l))
        .unwrap();
    assert_bits_eq(&l.pieces()[0].parameters, &want, "parameters");
}

#[test]
fn a_loft_of_joined_sections_is_unchanged_by_the_snapping() {
    // Section 0 alone, repeated with shifts, is joined bit for bit: no
    // control point moves, so each curve is what make_compatible returned.
    let joined: Vec<Vec<NurbsCurve>> = (0..3)
        .map(|k| {
            let kf = k as f64;
            let b = p(2.0, 1.0 + kf, kf);
            vec![
                line_curve(p(0.0, 0.0, kf), b, 0.0, 1.0),
                line_curve(b, p(4.0, 0.5, 2.0 * kf), 0.0, 1.0),
            ]
        })
        .collect();
    let l = run(&joined);
    let piece = &l.pieces()[0];
    for s in 0..2 {
        let col: Vec<NurbsCurve> = joined.iter().map(|r| r[s].clone()).collect();
        let want = make_compatible(&col, tolerance()).unwrap();
        for k in 0..3 {
            assert_eq!(piece.sections[k][s], want[k], "section {k}, segment {s}");
        }
    }
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[0]),
        column(&l.pieces()[0].surfaces[1], 0)
    );
}

// ---- a closed section of three segments ----

/// Fractions of the linear tolerance of the two joints and the seam, by
/// section. Section 0 is bitwise closed and joined.
const TRIANGLE_FRACTIONS: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [0.1, 0.2, 0.3], [0.4, 0.5, 0.6]];

/// A triangle whose second and third segments start a little off the end of
/// the one before, and whose last segment ends a little off the first
/// segment's start. Corner `V1` is shared exactly by segments 0 and 1.
fn triangle(k: usize) -> Vec<NurbsCurve> {
    let (s, h) = (1.0 + 0.5 * k as f64, k as f64);
    let g = TRIANGLE_FRACTIONS[k].map(|f| f * tolerance().linear());
    let (v0, v1, v2) = (p(0.0, 0.0, h), p(4.0 * s, 0.0, h), p(s, 3.0 * s, h + 0.25));
    let off = |q: Point3, g: f64, dx: f64, dy: f64| p(q.x + dx * g, q.y + dy * g, q.z);
    vec![
        line_curve(v0, v1, 0.0, 1.0),
        line_curve(off(v1, g[0], 0.6, 0.8), v2, 0.0, 2.0),
        line_curve(off(v2, g[1], 0.8, 0.6), off(v0, g[2], 0.6, -0.8), 5.0, 6.0),
    ]
}

fn triangles() -> Vec<Vec<NurbsCurve>> {
    (0..3).map(triangle).collect()
}

/// The two joint gaps and the seam gap of section `k`, from the inputs.
fn triangle_gaps(sections: &[Vec<NurbsCurve>], k: usize) -> [f64; 3] {
    let r = &sections[k];
    [
        distance(last_point(&r[0]), first_point(&r[1])),
        distance(last_point(&r[1]), first_point(&r[2])),
        distance(last_point(&r[2]), first_point(&r[0])),
    ]
}

#[test]
fn the_triangle_inputs_are_under_the_tolerance_and_not_all_joined() {
    let sections = triangles();
    assert_eq!(triangle_gaps(&sections, 0), [0.0; 3]);
    for k in 1..3 {
        for g in triangle_gaps(&sections, k) {
            assert!(g > 0.0 && g < tolerance().linear(), "section {k}: {g:e}");
        }
    }
}

#[test]
fn a_closed_loft_shares_its_seam_bit_for_bit() {
    let l = run(&triangles());
    assert_eq!(l.pieces()[0].surfaces.len(), 3);
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[0]),
        column(&l.pieces()[0].surfaces[1], 0),
        "joint 0"
    );
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[1]),
        column(&l.pieces()[0].surfaces[2], 0),
        "joint 1"
    );
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[2]),
        column(&l.pieces()[0].surfaces[0], 0),
        "seam"
    );
    for s in &l.pieces()[0].surfaces {
        assert_bits_eq(
            s.v_knots().as_slice(),
            l.pieces()[0].surfaces[0].v_knots().as_slice(),
            "v knots",
        );
    }
}

#[test]
fn a_closed_lofts_sections_hold_the_snapped_curves_including_the_seam() {
    let sections = triangles();
    let l = run(&sections);
    let tol = tolerance();
    let cols: Vec<Vec<CompatibleCurve>> = (0..3)
        .map(|s| {
            let col: Vec<NurbsCurve> = sections.iter().map(|r| r[s].clone()).collect();
            make_compatible(&col, tol).unwrap()
        })
        .collect();
    for k in 0..3 {
        let row = &l.pieces()[0].sections[k];
        // Segment 0 keeps its start and end.
        assert_eq!(row[0], cols[0][k], "section {k}, segment 0");
        // Each later segment starts at the end of the one before...
        for s in 1..3 {
            assert_eq!(
                bits(first_point(&row[s].curve)),
                bits(last_point(&row[s - 1].curve)),
                "section {k}, joint {}",
                s - 1
            );
        }
        // ...and the last one ends at the start of segment 0.
        assert_eq!(
            bits(last_point(&row[2].curve)),
            bits(first_point(&row[0].curve)),
            "section {k}, seam"
        );
        // Segment 1 only changed its first point; segment 2 its first and last.
        let (was1, was2) = (&cols[1][k].curve, &cols[2][k].curve);
        assert_eq!(bits(last_point(&row[1].curve)), bits(last_point(was1)));
        assert_eq!(
            bits(last_point(&row[1].curve)),
            bits(first_point(&row[2].curve))
        );
        assert_eq!(
            row[2].curve.control_points().len(),
            was2.control_points().len()
        );
        assert_bits_eq(row[2].curve.weights(), was2.weights(), "weights");
    }
}

#[test]
fn every_segment_of_a_closed_loft_is_met_within_the_largest_gap_it_moved_by() {
    let sections = triangles();
    let l = run(&sections);
    let size = size_of_sections(&sections);
    let gaps: Vec<[f64; 3]> = (0..3).map(|k| triangle_gaps(&sections, k)).collect();
    // Moved by: segment 0 nothing; segment 1 its first point by gap 0; segment 2
    // its first by gap 1 and its last by the seam gap. A convex combination of
    // two displacements is no longer than the longer.
    let moved: [fn(&[f64; 3]) -> f64; 3] = [|_| 0.0, |g| g[0], |g| g[1].max(g[2])];
    for s in 0..3 {
        assert_close_to(
            &l,
            s,
            |k, cc, u| point_of(&sections[k][s], cc, u),
            |k, cc| moved[s](&gaps[k]) + 1e-12 * size + cc.bound,
            "vs input",
        );
        assert_close_to(
            &l,
            s,
            |_, cc, u| cc.curve.point_at(u).unwrap(),
            |_, _| 1e-12 * size,
            "vs snapped",
        );
    }
}

#[test]
fn a_closed_lofts_parameters_come_from_the_snapped_sections() {
    let l = run(&triangles());
    let want = Parameterization::CENTRIPETAL
        .parameters_from_distances(&section_distances(&l))
        .unwrap();
    assert_bits_eq(&l.pieces()[0].parameters, &want, "parameters");
}
