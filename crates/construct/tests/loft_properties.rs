//! Properties of `loft` that hold whatever the sections are: dynamic range
//! (scaling by powers of two), reversal symmetry, translation invariance,
//! determinism, and parameters shared by segments of very different size.
//!
//! Transitivity does not apply to a surface (the spec says oracle 8, agreement
//! with `ruled`, stands in; it is in loft.rs).
//!
//! Bitwise assertions are made only where the arithmetic is exactly
//! equivariant: scaling every input coordinate and the tolerance by `2^k`
//! scales every difference, distance (`hypot` is exact under power-of-two
//! scaling away from overflow), sum and quotient exactly; `sqrt` of `2^k * d`
//! is `2^(k/2) * sqrt(d)` for even `k`; and the solver's matrix depends on the
//! parameters and knots only, so each column of the right-hand side scales
//! exactly. Odd `k` is not tested, because the square root would not be exact.

use crate::common;

use common::*;
use fit::Parameterization;
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_construct::{CompatibleCurve, Loft, LoftOptions, loft};
use std::f64::consts::FRAC_1_SQRT_2;

fn scaled_curve(c: &NurbsCurve, f: f64) -> NurbsCurve {
    let points = c
        .control_points()
        .iter()
        .map(|q| p(q.x * f, q.y * f, q.z * f))
        .collect();
    spline_curve(
        c.degree(),
        c.knots().as_slice().to_vec(),
        points,
        c.weights().to_vec(),
    )
}

fn moved_curve(c: &NurbsCurve, by: Point3) -> NurbsCurve {
    let points = c
        .control_points()
        .iter()
        .map(|q| p(q.x + by.x, q.y + by.y, q.z + by.z))
        .collect();
    spline_curve(
        c.degree(),
        c.knots().as_slice().to_vec(),
        points,
        c.weights().to_vec(),
    )
}

fn map_sections(
    sections: &[Vec<NurbsCurve>],
    f: impl Fn(&NurbsCurve) -> NurbsCurve,
) -> Vec<Vec<NurbsCurve>> {
    sections
        .iter()
        .map(|row| row.iter().map(&f).collect())
        .collect()
}

fn size_of_sections(sections: &[Vec<NurbsCurve>]) -> f64 {
    let all: Vec<&NurbsCurve> = sections.iter().flatten().collect();
    size_of(&all)
}

fn coords(points: &[Point3]) -> Vec<f64> {
    points.iter().flat_map(|q| [q.x, q.y, q.z]).collect()
}

/// Four quarter arcs of changing radius and height, with the middle weight
/// of a quarter circle: one segment, degree 3 across the sections.
fn arcs() -> Vec<Vec<NurbsCurve>> {
    let radii = [1.0, 2.5, 1.5, 3.0];
    let heights = [0.0, 1.0, 2.5, 3.0];
    (0..4)
        .map(|k| {
            let (r, h) = (radii[k], heights[k]);
            vec![spline_curve(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![p(r, 0.0, h), p(r, r, h), p(0.0, r, h)],
                vec![1.0, FRAC_1_SQRT_2, 1.0],
            )]
        })
        .collect()
}

/// Two bitwise joined segments of different degree, four sections.
fn joined(k: usize) -> Vec<NurbsCurve> {
    let (s, h) = (1.0 + 0.5 * k as f64, k as f64);
    let (a, m) = (p(0.0, 0.0, h), p(1.5 * s, -s, h + 1.0));
    let (b, c) = (p(2.0 * s, s, h + 0.5), p(3.0 * s, 3.5 * s, 1.5 * h));
    vec![
        spline_curve(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![a, m, b],
            vec![1.0, 0.8, 1.0],
        ),
        line_curve(b, c, 0.0, 2.0),
    ]
}

fn run(sections: &[Vec<NurbsCurve>], tolerance: Tolerance) -> Loft {
    loft(sections, LoftOptions::default(), tolerance).unwrap()
}

/// Five sections on one domain, quadratics of varied weights and points that
/// are not mirror images of each other.
fn lopsided() -> Vec<Vec<NurbsCurve>> {
    let weights = [0.6, 0.8, 1.0, 0.9, 0.7];
    (0..5)
        .map(|k| {
            let kf = k as f64;
            vec![spline_curve(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    p(0.2 * kf, 0.0, kf * kf * 0.4),
                    p(1.0 + 0.3 * kf, 1.5 - 0.2 * kf, kf),
                    p(2.0, 0.5 * kf, 0.3 * kf + 1.0),
                ],
                vec![1.0, weights[k], 1.0],
            )]
        })
        .collect()
}

// ---- dynamic range ----

#[test]
fn scaling_sections_and_tolerance_by_a_power_of_two_scales_the_surfaces_exactly() {
    let base_tolerance = tolerance();
    let cases: [(&str, Vec<Vec<NurbsCurve>>); 2] = [
        ("arcs", arcs()),
        ("two segments", (0..4).map(joined).collect()),
    ];
    for (name, sections) in cases {
        let base = run(&sections, base_tolerance);
        for k in [-40, -20, 20, 40] {
            let f = 2f64.powi(k);
            let scaled = map_sections(&sections, |c| scaled_curve(c, f));
            let t = Tolerance::new(base_tolerance.linear() * f, base_tolerance.angular()).unwrap();
            let got = run(&scaled, t);
            let what = format!("{name}, 2^{k}");
            assert_bits_eq(
                &got.pieces()[0].parameters,
                &base.pieces()[0].parameters,
                &format!("{what}: parameters"),
            );
            assert_eq!(
                got.pieces()[0].surfaces.len(),
                base.pieces()[0].surfaces.len()
            );
            for (g, b) in got.pieces()[0]
                .surfaces
                .iter()
                .zip(&base.pieces()[0].surfaces)
            {
                assert_bits_eq(g.weights(), b.weights(), &format!("{what}: weights"));
                assert_bits_eq(g.u_knots().as_slice(), b.u_knots().as_slice(), &what);
                assert_bits_eq(g.v_knots().as_slice(), b.v_knots().as_slice(), &what);
                let expected: Vec<f64> = coords(b.control_points()).iter().map(|x| x * f).collect();
                assert_bits_eq(
                    &coords(g.control_points()),
                    &expected,
                    &format!("{what}: points"),
                );
            }
        }
    }
}

#[test]
fn scaling_leaves_the_parameters_alone_for_every_parameterization() {
    let sections = arcs();
    for (name, parameterization) in [
        ("uniform", Parameterization::UNIFORM),
        ("centripetal", Parameterization::CENTRIPETAL),
        ("chord length", Parameterization::CHORD_LENGTH),
    ] {
        let options = LoftOptions::default().with_parameterization(parameterization);
        let base = loft(&sections, options, tolerance()).unwrap();
        for k in [-40, -20, 20, 40] {
            let f = 2f64.powi(k);
            let t = Tolerance::new(tolerance().linear() * f, tolerance().angular()).unwrap();
            let got = loft(&map_sections(&sections, |c| scaled_curve(c, f)), options, t).unwrap();
            assert_bits_eq(
                &got.pieces()[0].parameters,
                &base.pieces()[0].parameters,
                &format!("{name}, 2^{k}"),
            );
        }
    }
}

// ---- symmetry: reversing the sections ----

#[test]
fn reversed_sections_give_the_surface_with_v_turned_around() {
    let sections = lopsided();
    let size = size_of_sections(&sections);
    let forward = run(&sections, tolerance());
    let reversed: Vec<Vec<NurbsCurve>> = sections.iter().rev().cloned().collect();
    let backward = run(&reversed, tolerance());
    let (f, b) = (
        &forward.pieces()[0].surfaces[0],
        &backward.pieces()[0].surfaces[0],
    );
    assert_eq!(f.u_domain(), b.u_domain());
    for u in spaced(0.0, 1.0, 10) {
        for v in spaced(0.0, 1.0, 10) {
            let a = b.point_at(u, v).unwrap();
            let c = f.point_at(u, 1.0 - v).unwrap();
            let gap = (a - c).length();
            assert!(
                gap <= 1e-12 * size,
                "S'({u}, {v}) is {gap:e} from S({u}, 1 - {v})"
            );
        }
    }
    // The parameters are mirrored too, to rounding.
    let n = forward.pieces()[0].parameters.len();
    for k in 0..n {
        assert_near(
            backward.pieces()[0].parameters[k],
            1.0 - forward.pieces()[0].parameters[n - 1 - k],
            4.0 * EPS,
            &format!("parameter {k}"),
        );
    }
}

// ---- translation invariance ----

#[test]
fn translating_every_section_translates_the_surface() {
    let sections = arcs();
    let by = p(10.5, -7.25, 3.0);
    let moved = map_sections(&sections, |c| moved_curve(c, by));
    let size = size_of_sections(&moved);
    let (a, b) = (run(&sections, tolerance()), run(&moved, tolerance()));
    assert_eq!(a.pieces()[0].surfaces.len(), b.pieces()[0].surfaces.len());
    for (x, y) in a.pieces()[0]
        .parameters
        .iter()
        .zip(&b.pieces()[0].parameters)
    {
        assert_near(*y, *x, 1e-12, "parameter");
    }
    for u in spaced(0.0, 1.0, 10) {
        for v in spaced(0.0, 1.0, 10) {
            let before = a.pieces()[0].surfaces[0].point_at(u, v).unwrap();
            let after = b.pieces()[0].surfaces[0].point_at(u, v).unwrap();
            assert_point(
                after,
                [before.x + by.x, before.y + by.y, before.z + by.z],
                1e-12 * size,
                &format!("({u}, {v})"),
            );
        }
    }
}

#[test]
fn translating_a_two_segment_loft_keeps_its_net_shape() {
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(joined).collect();
    let by = p(-3.5, 12.0, 0.75);
    let moved = map_sections(&sections, |c| moved_curve(c, by));
    let size = size_of_sections(&moved);
    let (a, b) = (run(&sections, tolerance()), run(&moved, tolerance()));
    for (s, t) in a.pieces()[0].surfaces.iter().zip(&b.pieces()[0].surfaces) {
        // Weights depend on the sections' weights only, so they are the same
        // to rounding of the interpolation.
        for (x, y) in s.weights().iter().zip(t.weights()) {
            assert!((x - y).abs() <= 1e-12 * x, "weights {x} vs {y}");
        }
        for (q, r) in s.control_points().iter().zip(t.control_points()) {
            assert_point(
                *r,
                [q.x + by.x, q.y + by.y, q.z + by.z],
                1e-12 * size,
                "net point",
            );
        }
    }
}

// ---- determinism ----

#[test]
fn the_same_input_gives_the_same_loft_bit_for_bit() {
    let cases: [Vec<Vec<NurbsCurve>>; 3] = [arcs(), (0..4).map(joined).collect(), lopsided()];
    for sections in cases {
        let (a, b) = (run(&sections, tolerance()), run(&sections, tolerance()));
        assert_bits_eq(
            &a.pieces()[0].parameters,
            &b.pieces()[0].parameters,
            "parameters",
        );
        for (s, t) in a.pieces()[0].surfaces.iter().zip(&b.pieces()[0].surfaces) {
            assert_bits_eq(s.weights(), t.weights(), "weights");
            assert_bits_eq(
                &coords(s.control_points()),
                &coords(t.control_points()),
                "net",
            );
            assert_bits_eq(s.v_knots().as_slice(), t.v_knots().as_slice(), "v knots");
        }
        assert_eq!(a, b);
    }
}

#[test]
fn the_inputs_are_not_changed() {
    let sections = arcs();
    let copy = sections.clone();
    let _ = run(&sections, tolerance());
    assert_eq!(sections, copy);
}

// ---- shared parameters across segments of very different size ----

/// Segment 0 is about 1e-3 across, segment 1 about 1e3. They share the corner
/// `B_k` bit for bit.
fn tiny_and_huge(k: usize) -> Vec<NurbsCurve> {
    let kf = k as f64;
    let a = p(1e-3 * kf, 0.0, 0.0);
    let b = p(1e-3 * kf + 1e-3, 2e-3, 0.5e-3 * kf);
    let c = p(1e3 * 2f64.powi(k as i32), 1e3 * kf, 0.0);
    vec![line_curve(a, b, 0.0, 1.0), line_curve(b, c, 0.0, 1.0)]
}

/// The largest control-point distance per neighbouring pair, over `segments`.
fn distances(l: &Loft, segments: std::ops::Range<usize>) -> Vec<f64> {
    (0..l.pieces()[0].sections.len() - 1)
        .map(|k| {
            let mut largest = 0.0f64;
            for s in segments.clone() {
                let a = l.pieces()[0].sections[k][s].curve.control_points();
                let b = l.pieces()[0].sections[k + 1][s].curve.control_points();
                for (x, y) in a.iter().zip(b) {
                    largest = largest.max((y.x - x.x).hypot(y.y - x.y).hypot(y.z - x.z));
                }
            }
            largest
        })
        .collect()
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

fn met(l: &Loft, sections: &[Vec<NurbsCurve>], segment: usize, size: f64) {
    let surface: &NurbsSurface = &l.pieces()[0].surfaces[segment];
    let dom = surface.u_domain();
    for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
        let cc = &l.pieces()[0].sections[k][segment];
        for u in spaced(dom.start(), dom.end(), 32) {
            let got = surface.point_at(u, *t).unwrap();
            let want = point_of(&sections[k][segment], cc, u);
            let gap = (got - want).length();
            assert!(
                gap <= 1e-12 * size + cc.bound,
                "segment {segment}, section {k}, u {u}: {gap:e} vs size {size:e}"
            );
        }
    }
}

#[test]
fn segments_of_very_different_size_share_one_set_of_parameters_and_knots() {
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(tiny_and_huge).collect();
    let l = run(&sections, tolerance());
    assert_eq!(l.pieces()[0].surfaces.len(), 2);

    // The parameters follow the largest distance, the huge segment's.
    let all = distances(&l, 0..2);
    let huge = distances(&l, 1..2);
    let tiny = distances(&l, 0..1);
    assert_eq!(all, huge, "the huge segment sets the distance");
    let want = Parameterization::CENTRIPETAL
        .parameters_from_distances(&all)
        .unwrap();
    assert_bits_eq(&l.pieces()[0].parameters, &want, "parameters");
    // The tiny segment alone would have given others: it moves evenly.
    let alone = Parameterization::CENTRIPETAL
        .parameters_from_distances(&tiny)
        .unwrap();
    assert_ne!(l.pieces()[0].parameters, alone);

    // One knot vector for both.
    assert_bits_eq(
        l.pieces()[0].surfaces[0].v_knots().as_slice(),
        l.pieces()[0].surfaces[1].v_knots().as_slice(),
        "v knots",
    );

    // Each segment is met at its own scale: the tiny one to 1e-12 of its own
    // size, not of the huge one's.
    let tiny_sections: Vec<&NurbsCurve> = sections.iter().map(|row| &row[0]).collect();
    let huge_sections: Vec<&NurbsCurve> = sections.iter().map(|row| &row[1]).collect();
    met(&l, &sections, 0, size_of(&tiny_sections));
    met(&l, &sections, 1, size_of(&huge_sections));
}

#[test]
fn the_shared_corner_of_segments_of_different_size_stays_one_point() {
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(tiny_and_huge).collect();
    let l = run(&sections, tolerance());
    let n = l.pieces()[0].parameters.len();
    let last = l.pieces()[0].surfaces[0].u_knots().control_point_count() - 1;
    for j in 0..n {
        let end = l.pieces()[0].surfaces[0].control_points()[last * n + j];
        let start = l.pieces()[0].surfaces[1].control_points()[j];
        assert_eq!(
            [end.x.to_bits(), end.y.to_bits(), end.z.to_bits()],
            [start.x.to_bits(), start.y.to_bits(), start.z.to_bits()],
            "row {j}"
        );
        assert_eq!(
            l.pieces()[0].surfaces[0].weights()[last * n + j].to_bits(),
            l.pieces()[0].surfaces[1].weights()[j].to_bits()
        );
    }
}
