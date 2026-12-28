//! Moving the start of a closed curve.
//!
//! The oracles are knots, points and weights worked out by hand (a square, and
//! a circle turned a quarter), the original curve at mapped parameters, and the
//! boundaries of each check. The angle at the square's corner is exactly a
//! quarter turn: `atan2(1, 0)` is the double nearest pi/2, so the angular
//! tolerance can be put exactly at it, just under and just over.

use geometry::{ParameterRange, Point2, Point3};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

const POINT: f64 = 1e-13;

fn tolerance(linear: f64, angular: f64) -> Tolerance {
    Tolerance::new(linear, angular).unwrap()
}

/// A tolerance that lets the square's corner pass.
fn loose() -> Tolerance {
    tolerance(1e-7, 2.0)
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn curve(degree: usize, knots: &[f64], p: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = p.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

fn points(p: &[[f64; 3]]) -> Vec<Point3> {
    p.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// The unit square, counter-clockwise from the origin, over `[0, 4]`. It has a
/// corner at every knot, and at the start, a quarter turn.
fn square() -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0; 5],
    )
}

/// The unit circle in the plane z = 0 as nine control points and quarter-turn
/// arcs, starting at (1, 0, 0), over `[0, 4]`. Smooth at its start.
fn circle() -> NurbsCurve {
    let s = FRAC_1_SQRT_2;
    curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        &[
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ],
        &[1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0],
    )
}

/// `moved` at the parameter that `start` moves to `a`, against `original`.
fn assert_same_shape(original: &NurbsCurve, moved: &NurbsCurve, start: f64) {
    let (a, b) = (original.domain().start(), original.domain().end());
    for i in 0..=60 {
        let s = a + (b - a) * f64::from(i) / 60.0;
        let u = if s <= b - (start - a) {
            s + (start - a)
        } else {
            s - (b - start)
        };
        let d = distance(moved.point_at(s).unwrap(), original.point_at(u).unwrap());
        assert!(
            d <= POINT,
            "at {s}, which is {u} of the original: off by {d:e}"
        );
    }
}

#[test]
fn a_square_started_at_its_third_corner_is_as_worked_out_by_hand() {
    // Split at 2: the first half has knots 0 0 1 2 2, the second 2 2 3 4 4.
    // The second goes first, moved by -2, and the first after it, moved by 2.
    let c = square();
    let m = c
        .with_start(2.0, tolerance(1e-7, next_up(FRAC_PI_2)))
        .unwrap();
    assert_eq!(m.knots().as_slice(), &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]);
    assert_eq!(
        m.control_points(),
        points(&[
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ])
    );
    assert_eq!(m.weights(), &[1.0; 5]);
    assert_eq!(m.domain(), c.domain());
    assert_same_shape(&c, &m, 2.0);
}

#[test]
fn a_circle_turned_a_quarter_at_a_knot_is_as_worked_out_by_hand() {
    // Start at 1, the top: the points go round by two places, and the weights,
    // which are the same all round, with them.
    let s = FRAC_1_SQRT_2;
    let m = circle().with_start(1.0, tolerance(1e-7, 1e-11)).unwrap();
    assert_eq!(
        m.knots().as_slice(),
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0]
    );
    assert_eq!(
        m.control_points(),
        points(&[
            [0.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ])
    );
    assert_eq!(m.weights(), &[1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]);
}

#[test]
fn a_circle_turned_through_the_middle_of_an_arc_gets_a_new_start_on_the_circle() {
    // 1.5 is halfway along the second arc: the point at 135 degrees. The
    // piece after it, moved by -1.5, and the piece before, moved by 2.5.
    let c = circle();
    let m = c.with_start(1.5, tolerance(1e-7, 1e-11)).unwrap();
    assert_eq!(
        m.knots().as_slice(),
        &[
            0.0, 0.0, 0.0, 0.5, 0.5, 1.5, 1.5, 2.5, 2.5, 3.5, 3.5, 4.0, 4.0, 4.0
        ]
    );
    assert_eq!(m.domain(), c.domain());
    let (first, last) = (m.control_points()[0], *m.control_points().last().unwrap());
    assert_eq!(first, last);
    assert_eq!(m.weights()[0], *m.weights().last().unwrap());
    assert!(distance(first, Point3::new(-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0)) <= 1e-15);
    assert_same_shape(&c, &m, 1.5);
    for i in 0..=40 {
        let p = m.point_at(4.0 * f64::from(i) / 40.0).unwrap();
        assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-14 && p.z == 0.0);
    }
}

#[test]
fn a_new_start_inside_the_first_span_moves_every_knot() {
    let c = circle();
    for start in [0.25, 0.7, 2.9, 3.999] {
        let m = c.with_start(start, tolerance(1e-7, 1e-11)).unwrap();
        assert_eq!(m.domain(), c.domain());
        assert_same_shape(&c, &m, start);
        assert_eq!(m.control_points()[0], *m.control_points().last().unwrap());
    }
}

#[test]
fn a_domain_that_does_not_start_at_zero_is_kept() {
    // The square over [-2, 3] with corners at -1.5, 0 and 1, started at 0.5,
    // halfway along its third side. The part after it moves down by 2.5: 1
    // goes to -1.5 and 3 to 0.5. The part before it moves up by 2.5: -1.5 goes
    // to 1 and 0 to 2.5.
    let corners = square();
    let c = curve(
        1,
        &[-2.0, -2.0, -1.5, 0.0, 1.0, 3.0, 3.0],
        &corners
            .control_points()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect::<Vec<_>>(),
        &[1.0; 5],
    );
    let m = c.with_start(0.5, loose()).unwrap();
    assert_eq!(
        m.knots().as_slice(),
        &[-2.0, -2.0, -1.5, 0.5, 1.0, 2.5, 3.0, 3.0]
    );
    assert_eq!(
        m.control_points(),
        points(&[
            [0.5, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.5, 1.0, 0.0],
        ])
    );
    assert_same_shape(&c, &m, 0.5);
}

#[test]
fn the_end_knots_are_copied_where_the_moved_ones_round() {
    // Started at 0.5 over [0.2, 0.9]. The knot 0.6 goes to 0.2 + (0.6 - 0.5),
    // and the old end to 0.2 + (0.9 - 0.5), an ulp above 0.6. The new end from
    // there, another 0.5 - 0.2, would be 0.9000000000000001.
    let c = curve(
        1,
        &[0.2, 0.2, 0.5, 0.6, 0.9, 0.9],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0; 4],
    );
    let m = c.with_start(0.5, tolerance(1e-7, 4.0)).unwrap();
    assert_eq!(
        m.knots().as_slice(),
        &[0.2, 0.2, 0.3, 0.6000000000000001, 0.9, 0.9]
    );
}

/// A closed curve over `[-2, 3]` with uneven points and weights, and a knot at
/// 0.5 that is there twice if the degree is above 1.
fn closed_curve(degree: usize) -> NurbsCurve {
    let mut knots = vec![-2.0; degree + 1];
    knots.extend([-1.25, 0.5]);
    if degree > 1 {
        knots.push(0.5);
    }
    knots.push(1.75);
    knots.extend(vec![3.0; degree + 1]);
    let n = knots.len() - degree - 1;
    let mut p: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let i = i as f64;
            [(2.0 * i).sin(), (3.0 * i + 1.0).cos(), (5.0 * i).sin()]
        })
        .collect();
    p[n - 1] = p[0];
    let weights: Vec<f64> = (0..n).map(|i| 0.5 + (i * 7 % 5) as f64).collect();
    curve(degree, &knots, &p, &weights)
}

#[test]
fn curves_of_every_kind_of_degree_keep_their_shape() {
    // Between knots, at single knots and at the double one.
    for degree in [1, 2, 3, 5, rcad_nurbs::MAX_DEGREE] {
        let c = closed_curve(degree);
        for start in [-1.9, -1.25, 0.0, 0.5, 1.75, 2.75] {
            let m = c.with_start(start, tolerance(1e-7, 4.0)).unwrap();
            assert_eq!(m.domain(), c.domain());
            assert_eq!(m.control_points()[0], *m.control_points().last().unwrap());
            // The old start and end.
            assert_eq!(m.knots().multiplicity(-2.0 + (3.0 - start)), degree);
            assert_same_shape(&c, &m, start);
        }
    }
}

#[test]
fn the_ends_of_the_domain_give_an_exact_copy_even_with_a_corner_there() {
    let c = square();
    let default = Tolerance::default();
    assert_eq!(c.with_start(0.0, default).unwrap(), c);
    assert_eq!(c.with_start(4.0, default).unwrap(), c);
}

#[test]
fn a_start_outside_the_domain_is_refused_before_the_curve_is_looked_at() {
    // This curve is not closed either.
    let open = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 1.0],
    );
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    for start in [-f64::from_bits(1), -1.0, next_up(1.0), 2.0, f64::INFINITY] {
        assert_eq!(
            open.with_start(start, Tolerance::default()),
            Err(NurbsError::ParameterOutOfDomain {
                parameter: start,
                domain
            })
        );
    }
    assert!(matches!(
        open.with_start(f64::NAN, Tolerance::default()),
        Err(NurbsError::ParameterOutOfDomain { .. })
    ));
}

#[test]
fn an_open_curve_is_refused_with_the_distance_between_its_ends() {
    let open = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        &[1.0; 4],
    );
    assert_eq!(
        open.with_start(1.0, loose()),
        Err(NurbsError::NotClosed { distance: 1.0 })
    );
    // Even at an end of the domain, where nothing would move.
    assert_eq!(
        open.with_start(0.0, loose()),
        Err(NurbsError::NotClosed { distance: 1.0 })
    );
}

/// The square with its last point `gap` to the right of the first.
fn square_with_gap(gap: f64) -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [gap, 0.0, 0.0],
        ],
        &[1.0; 5],
    )
}

#[test]
fn ends_just_under_the_tolerance_apart_are_closed_and_at_it_are_not() {
    let t = 2f64.powi(-10);
    let tol = tolerance(t, 2.0);
    let under = next_down(t);
    let m = square_with_gap(under).with_start(2.0, tol).unwrap();
    // The curve at 2 is the point (1, 1, 0), the new start and end.
    assert_eq!(m.control_points()[0], Point3::new(1.0, 1.0, 0.0));
    assert_eq!(
        *m.control_points().last().unwrap(),
        Point3::new(1.0, 1.0, 0.0)
    );
    match square_with_gap(t).with_start(2.0, tol) {
        Err(NurbsError::NotClosed { distance }) => assert_eq!(distance, t),
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        square_with_gap(next_up(t)).with_start(2.0, tol),
        Err(NurbsError::NotClosed { .. })
    ));
}

#[test]
fn a_crease_at_the_old_start_is_refused_at_the_angular_tolerance_and_above() {
    let c = square();
    let corner = FRAC_PI_2;
    // The tangents are (0, -1, 0) where it ends and (1, 0, 0) where it starts.
    for angular in [next_down(corner), corner] {
        assert_eq!(
            c.with_start(2.0, tolerance(1e-7, angular)),
            Err(NurbsError::Crease { angle: corner }),
            "angular {angular}"
        );
    }
    assert!(c.with_start(2.0, tolerance(1e-7, next_up(corner))).is_ok());
}

#[test]
fn a_crease_is_found_at_any_size_of_the_curve() {
    // Products of these tangents are too small or too large for an f64.
    for size in [2f64.powi(-600), 2f64.powi(600)] {
        let p: Vec<[f64; 3]> = square()
            .control_points()
            .iter()
            .map(|p| [p.x * size, p.y * size, p.z * size])
            .collect();
        let c = curve(1, square().knots().as_slice(), &p, &[1.0; 5]);
        assert_eq!(
            c.with_start(2.0, Tolerance::default()),
            Err(NurbsError::Crease { angle: FRAC_PI_2 }),
            "size {size:e}"
        );
        assert!(c.with_start(2.0, loose()).is_ok(), "size {size:e}");
    }
}

#[test]
fn ends_too_far_from_their_neighbours_have_no_direction() {
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[
            [-f64::MAX, 0.0, 0.0],
            [f64::MAX, 0.0, 0.0],
            [-f64::MAX, 0.0, 0.0],
        ],
        &[1.0; 3],
    );
    assert_eq!(c.with_start(1.0, loose()), Err(NurbsError::Overflow));
}

#[test]
fn turning_straight_back_is_a_crease_of_half_a_turn() {
    assert_eq!(
        there_and_back().with_start(0.25, Tolerance::default()),
        Err(NurbsError::Crease { angle: PI })
    );
}

#[test]
fn a_small_crease_is_measured_accurately() {
    // It ends along x and starts along (1, 2^-30): an angle of 2^-30, less a
    // part in 2^61. The cosine of that is 1 to the last place.
    let angle = 2f64.powi(-30);
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, angle, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0; 5],
    );
    match c.with_start(2.0, tolerance(1e-7, angle * (1.0 - 1e-12))) {
        Err(NurbsError::Crease { angle: got }) => {
            assert!((got - angle).abs() <= 1e-15 * angle, "{got:e}");
        }
        other => panic!("{other:?}"),
    }
    let over = tolerance(1e-7, angle * (1.0 + 1e-12));
    assert!(c.with_start(2.0, over).is_ok());
}

#[test]
fn a_smooth_start_passes_the_default_tolerance() {
    let m = circle().with_start(2.5, Tolerance::default()).unwrap();
    assert_same_shape(&circle(), &m, 2.5);
}

#[test]
fn a_zero_tangent_is_an_error_not_a_crease_and_the_start_is_checked_first() {
    let zero_at_start = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
        &[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0; 4],
    );
    assert_eq!(
        zero_at_start.with_start(1.5, loose()),
        Err(NurbsError::UndefinedTangent { parameter: 0.0 })
    );
    let zero_at_end = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0; 4],
    );
    assert_eq!(
        zero_at_end.with_start(1.5, loose()),
        Err(NurbsError::UndefinedTangent { parameter: 3.0 })
    );
    // Both zero: the start is named.
    let zero_at_both = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
        &[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0; 5],
    );
    assert_eq!(
        zero_at_both.with_start(2.0, loose()),
        Err(NurbsError::UndefinedTangent { parameter: 0.0 })
    );
    // Nothing moves at an end, so nothing is compared.
    assert!(zero_at_start.with_start(0.0, loose()).is_ok());
}

#[test]
fn the_second_pieces_weights_are_scaled_to_meet_the_first() {
    // Closed in position only: the weights at the ends are 1 and 3.
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        &[1.0, 2.0, 4.0, 0.5, 3.0],
    );
    let m = c.with_start(2.0, loose()).unwrap();
    // Before: 4 0.5 3. After, times 3 / 1 so that it meets the 3: 3 6 12.
    assert_eq!(m.weights(), &[4.0, 0.5, 3.0, 6.0, 12.0]);
    assert_same_shape(&c, &m, 2.0);
}

/// Out along a line and back over it, so that it turns round completely at its
/// start: over `[0, 1]`, with one knot at 1/2.
fn there_and_back() -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]],
        &[1.0; 3],
    )
}

#[test]
fn a_new_start_so_close_to_the_old_one_that_knots_merge_is_an_error() {
    // An angle of pi, which the tolerance allows.
    let tol = tolerance(1e-7, 4.0);
    let c = there_and_back();
    // The piece [0, t] goes last and starts at 1 - t, rounded: 1 - 2^-54 is
    // halfway to 1 and ties to 1, which is where it ends.
    let half = 2f64.powi(-54);
    assert_eq!(
        c.with_start(half, tol),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
    // One ulp above is below the halfway point, and 2^-53 is exact.
    assert!(c.with_start(next_up(half), tol).is_ok());
    let t = 2f64.powi(-53);
    let m = c.with_start(t, tol).unwrap();
    assert_eq!(
        m.knots().as_slice(),
        &[0.0, 0.0, 0.5 - t, 1.0 - t, 1.0, 1.0]
    );
    // The new start is (2t, 2t, 0), at both ends.
    let p = Point3::new(2.0 * t, 2.0 * t, 0.0);
    assert_eq!(m.control_points()[0], p);
    assert_eq!(*m.control_points().last().unwrap(), p);
}

#[test]
fn knots_that_merge_at_the_old_end_are_named_in_order() {
    // Over [-1, e], with knots at -1/2 and 0, started at -1/2. The last two
    // knots, 0 and e, go to -1 + 1/2 and -1 + (e + 1/2). Doubles above 1/2 are
    // 2^-53 apart, so an e of 2^-54 is halfway and is lost.
    let over = |e: f64| {
        let c = curve(
            1,
            &[-1.0, -1.0, -0.5, 0.0, e, e],
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0],
            ],
            &[1.0; 4],
        );
        c.with_start(-0.5, tolerance(1e-7, 4.0))
    };
    let half = 2f64.powi(-54);
    assert_eq!(
        over(half),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
    let e = next_up(half);
    assert_eq!(
        over(e).unwrap().knots().as_slice(),
        &[-1.0, -1.0, -0.5, -0.5 + 2f64.powi(-53), e, e]
    );
}

fn square2() -> NurbsCurve2 {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    NurbsCurve2::new(
        knots,
        [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]
            .iter()
            .map(|&[u, v]| Point2::new(u, v))
            .collect(),
        vec![1.0; 5],
    )
    .unwrap()
}

#[test]
fn a_p_curve_moves_like_the_curve_and_ignores_the_corner() {
    let m = square2().with_start(2.0).unwrap();
    assert_eq!(m.knots().as_slice(), &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]);
    assert_eq!(
        m.control_points(),
        &[
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0)
        ]
    );
    assert_eq!(square2().with_start(4.0).unwrap(), square2());
}

#[test]
fn a_p_curve_gets_the_same_knots_points_and_weights_as_its_curve() {
    // In the plane z = 0, the p-curve has the curve's x and y.
    let flat = |c: &NurbsCurve| {
        let points = c.control_points().iter().map(|p| Point2::new(p.x, p.y));
        NurbsCurve2::new(c.knots().clone(), points.collect(), c.weights().to_vec()).unwrap()
    };
    let c = closed_curve(3);
    let m = c.with_start(0.7, tolerance(1e-7, 4.0)).unwrap();
    assert_eq!(flat(&c).with_start(0.7).unwrap(), flat(&m));
}

#[test]
fn a_p_curve_is_closed_only_if_its_ends_are_equal() {
    let tiny = f64::from_bits(1);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let c = NurbsCurve2::new(
        knots,
        [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, tiny]]
            .iter()
            .map(|&[u, v]| Point2::new(u, v))
            .collect(),
        vec![1.0; 5],
    )
    .unwrap();
    assert_eq!(
        c.with_start(2.0),
        Err(NurbsError::NotClosed { distance: tiny })
    );
    let domain = ParameterRange::new(0.0, 4.0).unwrap();
    assert_eq!(
        c.with_start(5.0),
        Err(NurbsError::ParameterOutOfDomain {
            parameter: 5.0,
            domain
        })
    );
}

#[test]
fn a_p_curve_with_a_collision_is_an_error() {
    let half = 2f64.powi(-54);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let c = NurbsCurve2::new(
        knots,
        vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 0.0),
        ],
        vec![1.0; 3],
    )
    .unwrap();
    assert_eq!(
        c.with_start(half),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
    assert!(c.with_start(2f64.powi(-53)).is_ok());
}

#[test]
fn the_errors_say_what_is_wrong() {
    let text = NurbsError::NotClosed { distance: 0.25 }.to_string();
    assert!(text.contains("0.25"), "{text}");
    let text = NurbsError::UndefinedTangent { parameter: 3.5 }.to_string();
    assert!(text.contains("3.5"), "{text}");
    let text = NurbsError::Crease { angle: 1.5 }.to_string();
    assert!(text.contains("1.5"), "{text}");
}

/// The unit square with these weights.
fn weighted_square(weights: [f64; 5]) -> NurbsCurve {
    let s = square();
    NurbsCurve::new(
        s.knots().clone(),
        s.control_points().to_vec(),
        weights.to_vec(),
    )
    .unwrap()
}

#[test]
fn a_crease_is_reported_before_the_split_fails_on_the_weights() {
    let c = weighted_square([1.0, 5e-324, 1.5e-323, 1e300, 1.0]);
    assert!(matches!(
        c.with_start(1.5, Tolerance::default()),
        Err(NurbsError::Crease { .. })
    ));
    assert_eq!(
        c.with_start(1.5, tolerance(1e-7, 4.0)),
        Err(NurbsError::WeightsTooFarApart)
    );
}

#[test]
fn weights_too_far_apart_to_scale_are_an_error() {
    let c = weighted_square([1e-300, 1.0, 4.0, 3.0, 1e300]);
    assert_eq!(
        c.with_start(2.0, loose()),
        Err(NurbsError::WeightsTooFarApart)
    );
}

#[test]
fn knots_from_the_start_on_are_checked_before_those_below_it() {
    // Both pairs around the start collapse: (0, e) onto -1, and (-e, 0) onto 1.
    let e = 2f64.powi(-60);
    let s = square();
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![-1.0, -1.0, -e, 0.0, e, 1.0, 1.0]).unwrap(),
        s.control_points().to_vec(),
        vec![1.0; 5],
    )
    .unwrap();
    assert_eq!(
        c.with_start(0.0, tolerance(1e-7, 4.0)),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: e
        })
    );
}

#[test]
fn a_knot_below_the_start_moves_to_where_the_first_piece_ends_plus_its_offset() {
    // Over [-2, -0.8] from -0.9: the second piece starts at a + (b - start),
    // rounded once, and a knot g goes to that plus (g - a).
    let (a, b, start) = (-2.0, -0.8, -0.9);
    for i in 1..110 {
        let g = -2.0 + 0.01 * f64::from(i);
        let c = curve(
            1,
            &[a, a, g, b, b],
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            &[1.0; 3],
        );
        let m = c.with_start(start, tolerance(1e-7, 4.0)).unwrap();
        let image = (a + (b - start)) + (g - a);
        assert!(
            m.knots().as_slice().contains(&image),
            "{g}: {:?}",
            m.knots()
        );
    }
}
