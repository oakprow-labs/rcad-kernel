//! `make_compatible`: one domain, one degree, one knot vector, end weights 1.
//!
//! Oracle values come from `oracle/compatible.py` (Fractions; each value is
//! the exact rational rounded once to f64).  Knots that are near but not equal
//! are the business of `knot_merge.rs`; here knots are equal or far apart.

use crate::common;

use common::*;
use nurbs::{MAX_KNOT, NurbsCurve};
use rcad_construct::{DomainMap, make_compatible};
use std::f64::consts::{FRAC_PI_2, PI};

// ---- weights ----------------------------------------------------------

#[test]
fn a_single_curve_has_its_weights_divided_by_the_first() {
    // oracle/compatible.py "T1": [2, 1, 2] / 2 = [1, 0.5, 1], exact (power of 2).
    let input = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(2.0, 0.0, 0.0)],
        vec![2.0, 1.0, 2.0],
    );
    let out = make_compatible(std::slice::from_ref(&input), tolerance()).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].curve.weights(), &[1.0, 0.5, 1.0]);
    assert_eq!(out[0].curve.control_points(), input.control_points());
    assert_bits_eq(
        out[0].curve.knots().as_slice(),
        input.knots().as_slice(),
        "knots",
    );
    // The point does not move: oracle "T1b", C(0.5) = (1, 2/3, 0).
    let point = out[0].curve.point_at(0.5).unwrap();
    assert_point(
        point,
        [1.0, 0.6666666666666666, 0.0],
        rounding(2.0),
        "C(0.5)",
    );
    assert_eq!(out[0].bound, 0.0);
    assert_eq!(out[0].knot_shift, 0.0);
}

#[test]
fn a_curve_whose_end_weights_are_already_one_comes_back_bit_for_bit() {
    let input = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 2.0, 0.0), p(2.0, 0.0, 0.0)],
        vec![1.0, 0.5, 1.0],
    );
    let out = make_compatible(std::slice::from_ref(&input), tolerance()).unwrap();
    assert_eq!(out[0].curve, input);
    assert_eq!(
        out[0].map,
        DomainMap {
            from: input.domain(),
            to: input.domain()
        }
    );
    assert_eq!(out[0].bound, 0.0);
    assert_eq!(out[0].knot_shift, 0.0);
}

#[test]
fn rational_curves_keep_their_shape_when_their_weights_are_scaled() {
    // A rational quadratic with end weights 4, and a quarter circle (end weights 1).
    let rational = spline_curve(
        2,
        vec![3.0, 3.0, 3.0, 7.0, 7.0, 7.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 3.0, 0.0), p(4.0, 0.0, 1.0)],
        vec![4.0, 6.0, 4.0],
    );
    let arc = circle_curve(unit_frame_at(0.0), 2.0, range(0.0, FRAC_PI_2));
    let curves = [rational.clone(), arc.clone()];
    let out = make_compatible(&curves, tolerance()).unwrap();
    let size = size_of(&[&rational, &arc]);
    for (i, curve) in curves.iter().enumerate() {
        assert_eq!(out[i].curve.weights()[0], 1.0, "curve {i}");
        assert_eq!(*out[i].curve.weights().last().unwrap(), 1.0, "curve {i}");
        let gap = shape_gap(curve, &out[i], 1000);
        assert!(gap <= out[i].bound + rounding(size), "curve {i}: {gap:e}");
    }
}

// ---- domain -----------------------------------------------------------

#[test]
fn every_curve_takes_the_first_curves_domain_exactly() {
    let a = line_curve(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), 1.0, 3.0);
    let b = line_curve(p(0.0, 1.0, 0.0), p(4.0, 2.0, 0.0), 10.0, 18.0);
    let c = bezier_curve(2, -5.0, 0.25, 1.0);
    let out = make_compatible(&[a.clone(), b.clone(), c.clone()], tolerance()).unwrap();
    for (i, o) in out.iter().enumerate() {
        let d = o.curve.domain();
        assert_eq!(d.start().to_bits(), 1.0f64.to_bits(), "curve {i}");
        assert_eq!(d.end().to_bits(), 3.0f64.to_bits(), "curve {i}");
        assert_eq!(o.map.to, a.domain(), "curve {i}");
    }
    assert_eq!(
        out[0].map,
        DomainMap {
            from: a.domain(),
            to: a.domain()
        },
        "first: identity"
    );
    assert_eq!(out[1].map.from, b.domain());
    assert_eq!(out[2].map.from, c.domain());
    // [10, 18] -> [1, 3]: u = 14 is the middle, so 2.  1 + (14 - 10) * (2 / 8) = 2, exact.
    assert_eq!(out[1].map.apply(14.0), 2.0);
    assert_eq!(out[1].map.apply(10.0), 1.0);
    assert_eq!(out[1].map.apply(18.0), 3.0);
}

#[test]
fn domain_map_apply_matches_the_formula_in_f64() {
    // oracle/compatible.py "apply": Python floats follow the same IEEE rounding,
    // evaluated as c + (u - a) * ((d - c) / (b - a)), left to right.
    let m = |a, b, c, d| DomainMap {
        from: range(a, b),
        to: range(c, d),
    };
    assert_eq!(m(0.0, 3.0, 0.0, 1.0).apply(1.0), 0.3333333333333333);
    assert_eq!(m(0.0, 3.0, 0.0, 1.0).apply(2.0), 0.6666666666666666);
    assert_eq!(m(2.0, 4.0, 10.0, 11.0).apply(3.0), 10.5);
    assert_eq!(m(-1.0, 1.0, 0.0, 0.1).apply(0.3), 0.065);
    assert_eq!(m(1.0, 2.0, 524288.0, 1048576.0).apply(1.5), 786432.0);
    assert_eq!(m(0.0, 1.0, -1048576.0, -524288.0).apply(0.25), -917504.0);
    assert_eq!(m(0.0, 1.0, -1048576.0, 1048576.0).apply(0.25), -524288.0);
}

#[test]
fn domain_map_sends_ends_to_ends_exactly_and_the_identity_to_itself() {
    let ranges = [
        (0.0, 1.0),
        (0.1, 0.7),
        (-3.3, 9.9),
        (0.0, 2f64.powi(-20)),
        (524288.0, 1048576.0),
        (-MAX_KNOT, MAX_KNOT),
        (1.0 / 3.0, 2.0 / 3.0),
    ];
    for &(a, b) in &ranges {
        for &(c, d) in &ranges {
            let map = DomainMap {
                from: range(a, b),
                to: range(c, d),
            };
            assert_eq!(map.apply(a).to_bits(), c.to_bits(), "{a}..{b} -> {c}..{d}");
            assert_eq!(map.apply(b).to_bits(), d.to_bits(), "{a}..{b} -> {c}..{d}");
        }
        let identity = DomainMap {
            from: range(a, b),
            to: range(a, b),
        };
        for u in spaced(a, b, 100) {
            assert_eq!(identity.apply(u).to_bits(), u.to_bits(), "identity at {u}");
        }
    }
}

#[test]
fn domain_map_never_reverses_the_order() {
    let ranges = [
        (0.0, 3.0, 0.0, 1.0),
        (-7.0, 0.3, 524288.0, 1048576.0),
        (0.0, 1.0, 0.0, 2f64.powi(-20)),
    ];
    for (a, b, c, d) in ranges {
        let map = DomainMap {
            from: range(a, b),
            to: range(c, d),
        };
        let mut last = map.apply(a);
        for u in spaced(a, b, 1000).into_iter().skip(1) {
            let image = map.apply(u);
            assert!(image >= last, "{a}..{b}: {u}");
            last = image;
        }
    }
}

// ---- degree -----------------------------------------------------------

#[test]
fn a_lower_degree_curve_is_raised_to_the_highest() {
    // Line (0,0,0)-(3,0,0), degree 1, with a quadratic Bezier.  The raised
    // line has x = 0, 1.5, 3 at its three points (oracle "elevated line x").
    let line = line_curve(p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0), 0.0, 1.0);
    let quad = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 1.0, 0.0), p(1.5, 2.0, 0.0), p(3.0, 1.0, 0.0)],
        vec![1.0; 3],
    );
    let out = make_compatible(&[line.clone(), quad.clone()], tolerance()).unwrap();
    assert_eq!(out[0].curve.degree(), 2);
    assert_eq!(out[1].curve.degree(), 2);
    let x: Vec<f64> = out[0].curve.control_points().iter().map(|q| q.x).collect();
    assert_eq!(x.len(), 3);
    for (got, want) in x.iter().zip([0.0, 1.5, 3.0]) {
        assert_near(*got, want, rounding(3.0), "raised line");
    }
    assert!(out[0].bound >= 0.0 && out[0].bound.is_finite());
    assert!(
        out[0].bound <= rounding(3.0),
        "a line raised once: {:e}",
        out[0].bound
    );
    assert_eq!(out[1].bound, 0.0, "the quadratic needed no elevation");
    assert!(shape_gap(&line, &out[0], 1000) <= out[0].bound + rounding(3.0));
}

#[test]
fn degrees_24_and_25_give_25_and_only_the_lower_is_raised() {
    // The highest degree allowed is MAX_DEGREE = 25.  Boundary: 25 itself, and 24 under it.
    let low = bezier_curve(24, 0.0, 1.0, 1.0);
    let high = bezier_curve(25, 0.0, 1.0, 1.0);
    let out = make_compatible(&[low.clone(), high.clone()], tolerance()).unwrap();
    assert_eq!(out[0].curve.degree(), 25);
    assert_eq!(out[1].curve.degree(), 25);
    assert_eq!(out[1].bound, 0.0);
    assert!(out[0].bound.is_finite());
    assert_eq!(out[0].curve.control_points().len(), 26);
    assert!(shape_gap(&low, &out[0], 1000) <= out[0].bound + rounding(size_of(&[&low])));
    // Both 25: nothing is raised.
    let both = make_compatible(&[high.clone(), high.clone()], tolerance()).unwrap();
    assert_eq!(both[0].bound, 0.0);
    assert_eq!(both[1].bound, 0.0);
}

#[test]
fn end_weights_of_three_and_three_come_back_as_one() {
    // Rational quadratic, weights [3, 2, 3] / 3 = [1, 2/3, 1]; the shape is kept.
    // Oracle, Fractions by hand: at 0.5 the Bernstein weights are 1/4, 1/2, 1/4, so
    // the numerator is (1/4)(3)P0 + (1/2)(2)P1 + (1/4)(3)P2 = (4, 3, 3/4) and the
    // denominator 3/4 + 1 + 3/4 = 5/2: the point is (8/5, 6/5, 3/10).
    let input = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 3.0, 0.0), p(4.0, 0.0, 1.0)],
        vec![3.0, 2.0, 3.0],
    );
    let out = make_compatible(std::slice::from_ref(&input), tolerance()).unwrap();
    let w = out[0].curve.weights();
    assert_eq!(w[0], 1.0);
    assert_eq!(w[2], 1.0);
    assert_near(w[1], 2.0 / 3.0, EPS, "middle weight");
    assert_point(
        out[0].curve.point_at(0.5).unwrap(),
        [1.6, 1.2, 0.3],
        rounding(4.0),
        "C(0.5)",
    );
    assert!(shape_gap(&input, &out[0], 1000) <= rounding(4.0));
    assert_eq!(out[0].bound, 0.0);
}

#[test]
fn the_bound_of_a_curve_raised_twice_is_the_sum_of_the_two_elevation_bounds() {
    // Degree 1 with an interior knot, against a cubic: two elevations.
    let low = curve_with_knots(1, 0.0, 1.0, &[0.5], 2.0);
    let high = bezier_curve(3, 0.0, 1.0, 2.0);
    let (once, first) = low.elevate_degree().unwrap();
    let (_, second) = once.elevate_degree().unwrap();
    let out = make_compatible(&[low.clone(), high], tolerance()).unwrap();
    assert_eq!(out[0].curve.degree(), 3);
    assert!(first.bound > 0.0 && second.bound > 0.0);
    assert_eq!(
        out[0].bound.to_bits(),
        (first.bound + second.bound).to_bits()
    );
    assert_eq!(out[1].bound, 0.0);
    assert!(shape_gap(&low, &out[0], 1000) <= out[0].bound + rounding(2.0));
}

// ---- knots ------------------------------------------------------------

fn union_inputs() -> (NurbsCurve, NurbsCurve) {
    // Degree 2.  A has the knot 0.5; B has 0.25 and 0.75.  Union: 0.25, 0.5, 0.75.
    let a = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 2.0, 0.0),
            p(3.0, 2.0, 1.0),
            p(4.0, 0.0, 1.0),
        ],
        vec![1.0; 4],
    );
    let b = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0],
        vec![
            p(0.0, 1.0, 0.0),
            p(1.0, 3.0, 0.0),
            p(2.0, 3.0, 1.0),
            p(3.0, 1.0, 1.0),
            p(4.0, 1.0, 0.0),
        ],
        vec![1.0; 5],
    );
    (a, b)
}

#[test]
fn the_output_knot_vector_is_the_union_with_the_larger_multiplicity() {
    let (a, b) = union_inputs();
    let out = make_compatible(&[a.clone(), b.clone()], tolerance()).unwrap();
    let want = [0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0];
    assert_bits_eq(out[0].curve.knots().as_slice(), &want, "A");
    assert_bits_eq(out[1].curve.knots().as_slice(), &want, "B");
    // Control points by Boehm insertion in exact rationals (oracle/compatible.py,
    // "A after inserting 0.25 and 0.75", "B after inserting 0.5").
    let want_a = [
        [0.0, 0.0, 0.0],
        [0.5, 1.0, 0.0],
        [1.5, 2.0, 0.25],
        [2.5, 2.0, 0.75],
        [3.5, 1.0, 1.0],
        [4.0, 0.0, 1.0],
    ];
    let want_b = [
        [0.0, 1.0, 0.0],
        [1.0, 3.0, 0.0],
        [1.6666666666666667, 3.0, 0.6666666666666666],
        [2.3333333333333335, 2.3333333333333335, 1.0],
        [3.0, 1.0, 1.0],
        [4.0, 1.0, 0.0],
    ];
    for (curve, want) in [(&out[0].curve, want_a), (&out[1].curve, want_b)] {
        assert_eq!(curve.control_points().len(), 6);
        for (q, w) in curve.control_points().iter().zip(want) {
            assert_point(*q, w, 8.0 * EPS * 4.0, "control point");
        }
    }
    assert_eq!(out[0].bound, 0.0, "no elevation, no bound");
    assert_eq!(out[1].bound, 0.0);
    for (o, input) in out.iter().zip([&a, &b]) {
        assert!(shape_gap(input, o, 1000) <= rounding(4.0));
    }
}

#[test]
fn a_knot_of_higher_multiplicity_in_one_curve_is_matched_in_the_other() {
    // A has 0.5 twice (degree 2, so a corner); B once.  B gets 0.5 once more:
    // oracle "B2 after inserting 0.5 once more".
    let a = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 2.0, 0.0),
            p(2.0, 3.0, 0.0),
            p(3.0, 2.0, 1.0),
            p(4.0, 0.0, 1.0),
        ],
        vec![1.0; 5],
    );
    let b = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        vec![
            p(0.0, 1.0, 0.0),
            p(1.0, 3.0, 0.0),
            p(3.0, 3.0, 1.0),
            p(4.0, 1.0, 1.0),
        ],
        vec![1.0; 4],
    );
    let out = make_compatible(&[a.clone(), b.clone()], tolerance()).unwrap();
    let want = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    assert_bits_eq(out[0].curve.knots().as_slice(), &want, "A");
    assert_bits_eq(out[1].curve.knots().as_slice(), &want, "B");
    assert_eq!(
        out[0].curve, a,
        "A already had the common vector: unchanged"
    );
    let want_b = [
        [0.0, 1.0, 0.0],
        [1.0, 3.0, 0.0],
        [2.0, 3.0, 0.5],
        [3.0, 3.0, 1.0],
        [4.0, 1.0, 1.0],
    ];
    for (q, w) in out[1].curve.control_points().iter().zip(want_b) {
        assert_point(*q, w, 8.0 * EPS * 4.0, "B control point");
    }
}

#[test]
fn knots_that_become_equal_through_the_domain_map_are_one_knot() {
    // First on [0, 1] with the knot 0.5; second on [0, 2] with the knot 1.0.
    // 0 + (1 - 0) * ((1 - 0) / (2 - 0)) = 0.5 exactly: no insertion is needed.
    let a = curve_with_knots(1, 0.0, 1.0, &[0.5], 1.0);
    let b = curve_with_knots(1, 0.0, 2.0, &[1.0], 1.0);
    let out = make_compatible(&[a, b.clone()], tolerance()).unwrap();
    assert_bits_eq(
        out[0].curve.knots().as_slice(),
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        "A",
    );
    assert_bits_eq(
        out[1].curve.knots().as_slice(),
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        "B",
    );
    assert_eq!(
        out[1].curve.control_points(),
        b.control_points(),
        "no point added"
    );
    assert_eq!(out[1].knot_shift, 0.0);
}

#[test]
fn three_curves_of_every_kind_end_up_with_one_knot_vector_and_one_degree() {
    let a = line_curve(p(0.0, 0.0, 0.0), p(4.0, 1.0, 0.0), 0.0, 1.0);
    let b = curve_with_knots(2, 5.0, 9.0, &[6.0, 8.0], 2.0);
    let c = curve_with_knots(3, -2.0, 2.0, &[-1.0, 0.0, 1.5], 3.0);
    let inputs = [a, b, c];
    let out = make_compatible(&inputs, tolerance()).unwrap();
    let size = size_of(&[&inputs[0], &inputs[1], &inputs[2]]);
    for o in &out {
        assert_eq!(o.curve.degree(), 3);
        assert_bits_eq(
            o.curve.knots().as_slice(),
            out[0].curve.knots().as_slice(),
            "knots",
        );
        assert_eq!(o.curve.weights()[0], 1.0);
        assert_eq!(*o.curve.weights().last().unwrap(), 1.0);
        assert_eq!(
            o.curve.control_points().len(),
            out[0].curve.control_points().len()
        );
    }
    // Interior knots, mapped onto [0, 1] (all three maps are exact): 0.25 and
    // 0.75 (b); 0.25, 0.5 and 0.875 (c). Raising b from degree 2 to 3 keeps its
    // continuity, so its two knots become double; c's stay simple. The union
    // takes the larger multiplicity at each: 0.25 and 0.75 twice, 0.5 and
    // 0.875 once.
    let want = [0.25, 0.25, 0.5, 0.75, 0.75, 0.875];
    assert_bits_eq(&interior_knots(&out[0].curve), &want, "interior knots");
    for (i, input) in inputs.iter().enumerate() {
        let gap = shape_gap(input, &out[i], 1000);
        assert!(gap <= out[i].bound + rounding(size), "curve {i}: {gap:e}");
    }
}

#[test]
fn arcs_of_different_extent_keep_their_shape() {
    // Two rational arcs with different knots and domains (design.md: circles are
    // compared as point sets, never at equal parameters).  The shape is checked
    // through the map, within the elevation bound and rounding.
    let quarter = circle_curve(unit_frame_at(0.0), 2.0, range(0.0, FRAC_PI_2));
    let half = circle_curve(unit_frame_at(1.0), 3.0, range(0.0, PI));
    let out = make_compatible(&[quarter.clone(), half.clone()], tolerance()).unwrap();
    let size = size_of(&[&quarter, &half]);
    for (o, input) in out.iter().zip([&quarter, &half]) {
        assert_bits_eq(
            o.curve.knots().as_slice(),
            out[0].curve.knots().as_slice(),
            "knots",
        );
        assert!(shape_gap(input, o, 1000) <= o.bound + rounding(size));
        assert_eq!(o.curve.weights()[0], 1.0);
    }
    // The half circle's end: radius 3 at height 1, at angle pi.
    let last = out[1].curve.point_at(out[1].curve.domain().end()).unwrap();
    assert_point(last, [-3.0, 0.0, 1.0], rounding(3.0), "half circle's end");
}

// ---- properties -------------------------------------------------------

#[test]
fn compatible_curves_are_their_own_compatible_form_bit_for_bit() {
    let (a, b) = union_inputs();
    let first = make_compatible(&[a, b], tolerance()).unwrap();
    let again = make_compatible(
        &[first[0].curve.clone(), first[1].curve.clone()],
        tolerance(),
    )
    .unwrap();
    for i in 0..2 {
        assert_same_net(&again[i].curve, &first[i].curve, "idempotent");
        let d = first[i].curve.domain();
        assert_eq!(again[i].map, DomainMap { from: d, to: d });
        assert_eq!(again[i].bound, 0.0);
        assert_eq!(again[i].knot_shift, 0.0);
    }
}

#[test]
fn permuting_the_input_permutes_the_output_and_leaves_the_knots_alone() {
    // All domains equal, so the first curve's domain is the same whoever is first.
    let inputs = [
        curve_with_knots(1, 0.0, 1.0, &[0.5], 1.0),
        curve_with_knots(2, 0.0, 1.0, &[0.25, 0.75], 2.0),
        curve_with_knots(3, 0.0, 1.0, &[0.5], 3.0),
        bezier_curve(2, 0.0, 1.0, 1.0),
    ];
    let reference = make_compatible(&inputs, tolerance()).unwrap();
    for order in permutations(inputs.len()) {
        let shuffled: Vec<NurbsCurve> = order.iter().map(|&i| inputs[i].clone()).collect();
        let out = make_compatible(&shuffled, tolerance()).unwrap();
        for (slot, &i) in order.iter().enumerate() {
            assert_same_net(&out[slot].curve, &reference[i].curve, &format!("{order:?}"));
            assert_eq!(
                out[slot].bound.to_bits(),
                reference[i].bound.to_bits(),
                "{order:?}"
            );
        }
    }
}

// ---- boundaries and dynamic range ------------------------------------

#[test]
fn changed_knots_stay_inside_max_knot() {
    // First on [2^19, 2^20] (its end is MAX_KNOT itself) and on [-2^20, -2^19];
    // second on [0, 1] with the knots 0.3 and 0.6.  The mapped knots are the
    // rounded exact values (oracle "map [0,1]->..."): 681574.4 and 838860.8
    // above, -891289.6 and -734003.2 below.
    let cases = [
        (524288.0, 1048576.0, [681574.4, 838860.8]),
        (-1048576.0, -524288.0, [-891289.6, -734003.2]),
    ];
    for (c, d, want) in cases {
        let first = bezier_curve(2, c, d, 1.0);
        let second = curve_with_knots(2, 0.0, 1.0, &[0.3, 0.6], 1.0);
        let out = make_compatible(&[first, second.clone()], tolerance()).unwrap();
        for o in &out {
            assert!(
                o.curve
                    .knots()
                    .as_slice()
                    .iter()
                    .all(|k| k.abs() <= MAX_KNOT)
            );
            assert_eq!(o.curve.domain().start(), c);
            assert_eq!(o.curve.domain().end(), d);
        }
        assert_bits_eq(&interior_knots(&out[1].curve), &want, "second's knots");
        assert!(shape_gap(&second, &out[1], 1000) <= rounding(1.0));
    }
}

#[test]
fn the_whole_dynamic_range_of_domains_and_sizes() {
    let domains = [
        (0.0, 2f64.powi(-20)),
        (0.0, 1.0),
        (524288.0, 1048576.0),
        (-MAX_KNOT, MAX_KNOT),
    ];
    for (c, d) in domains {
        for size in [1e-3, 1.0, 1024.0, 1048576.0] {
            let first = curve_with_knots(2, c, d, &[c + (d - c) * 0.5], size);
            let second = curve_with_knots(1, 0.0, 1.0, &[0.25, 0.5], size);
            let out = make_compatible(&[first.clone(), second.clone()], tolerance()).unwrap();
            let label = format!("[{c}, {d}] size {size}");
            assert_eq!(out[1].curve.domain(), first.domain(), "{label}");
            assert_bits_eq(
                out[0].curve.knots().as_slice(),
                out[1].curve.knots().as_slice(),
                &label,
            );
            let top = size_of(&[&first, &second]);
            for (o, input) in out.iter().zip([&first, &second]) {
                let gap = shape_gap(input, o, 1000);
                assert!(gap <= o.bound + rounding(top), "{label}: {gap:e}");
            }
        }
    }
}
