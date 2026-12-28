//! Where a leaning plane with a cylinder turns from one answer into another:
//! at the tolerance and at the rounding, on each side.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{frame, plane, range, tol};
use crate::support::{CheckOptions, Violation, intersection_violations};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, solve};
use crate::surface_plane_cylinder_conics::{
    WIDE, is_circle, is_ellipse, level, only_curve, round_of, samples, tilted,
};
use geometry::{Cylinder, Ellipse, ParameterRange, Plane, Point3, Surface};
use numeric::Tolerance;
use rcad_intersect::{IntersectError, PointKind, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, TAU};

#[test]
fn square_is_less_than_the_tolerance_over_the_diameter() {
    // The normal (2^-30, 0, 1) is kept bit for bit, so that the sine of the
    // lean is 2^-30 and the diameter times it is exactly the tolerance.
    let sine = 2.0_f64.powi(-30);
    let f = frame([0.0; 3], [sine, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let flat = plane(f, (-1e6, 1e6), (-1e6, 1e6));
    let exactly = 524_288.0;
    for (radius, circle) in [
        (exactly - 2.0_f64.powi(-20), true),
        (exactly, false),
        (exactly + 2.0_f64.powi(-20), false),
    ] {
        let round = round_of(radius, range(0.0, 0.01), (-100.0, 100.0));
        let result = solve(&flat, &round, binary_tol());
        let curve = only_curve(&result);
        assert_eq!(is_circle(curve), circle, "{radius}");
        assert_eq!(is_ellipse(curve), !circle, "{radius}");
    }
}

#[test]
fn a_tilt_from_square_is_a_circle_up_to_the_tolerance() {
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    let at = |share: f64| (share * tol().linear() / 4.0).asin();
    for (angle, circle) in [
        (1e-12, true),
        (1e-11, true),
        (1e-10, true),
        (at(0.999), true),
        (at(1.001), false),
        (1e-5, false),
    ] {
        for angle in [angle, -angle] {
            let flat = tilted(angle, 1.5, WIDE, WIDE);
            for (first, second) in [
                (&flat as &dyn Surface, &round as &dyn Surface),
                (&round, &flat),
            ] {
                let result = checked(first, second);
                let curve = only_curve(&result);
                assert_eq!(is_circle(curve), circle, "{angle}");
                assert!(curve.closed && curve.error <= tol().linear(), "{curve:?}");
            }
        }
    }
}

/// The plane x = `at` leaning by `angle` off the z axis, about its line at
/// z = 0.
fn off_the_axis(at: f64, angle: f64, u: (f64, f64), v: (f64, f64)) -> Plane {
    let (sin, cos) = angle.sin_cos();
    plane(
        frame([at, 0.0, 0.0], [cos, 0.0, sin], [0.0, 1.0, 0.0]),
        u,
        v,
    )
}

#[test]
fn a_plane_a_little_off_the_axis_is_a_very_long_ellipse() {
    let angle: f64 = 1e-5;
    let flat = off_the_axis(1.0, angle, WIDE, WIDE);
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    for (first, second) in [
        (&flat as &dyn Surface, &round as &dyn Surface),
        (&round, &flat),
    ] {
        let result = checked(first, second);
        assert_eq!(result.curves().len(), 2, "{result:?}");
        for curve in result.curves() {
            let ellipse = curve.curve.as_any().downcast_ref::<Ellipse>().unwrap();
            assert!((ellipse.x_radius() * angle.sin() - 2.0).abs() < 1e-9);
            assert!(!curve.closed && curve.error <= tol().linear());
            for p in samples(curve) {
                assert!((p.x.hypot(p.y) - 2.0).abs() < 1e-8, "{p:?}");
                assert!((angle.cos() * (p.x - 1.0) + angle.sin() * p.z).abs() < 1e-8);
                assert!((-1e-8..=3.0 + 1e-8).contains(&p.z), "{p:?}");
            }
        }
        // x = 1 - z tan(angle) where the plane meets the cylinder.
        let end = |z: f64, side: f64| {
            let x = 1.0 - z * angle.tan();
            Point3::new(x, side * (4.0 - x * x).sqrt(), z)
        };
        let ends = [1.0, -1.0].map(|side| [end(0.0, side), end(3.0, side)]);
        assert_same_ends(&all_ends(&result), &ends, 1e-8);
    }
}

// The points of an ellipse are rounded by about `64 eps` of how far it reaches
// from the origin, here 3 mm divided by the angle.
#[test]
fn an_ellipse_is_refused_where_its_points_round_by_the_tolerance() {
    let limit = 3.0 * 64.0 * f64::EPSILON / tol().linear();
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 1e4));
    for (share, solved) in [(1.1, true), (0.9, false)] {
        let flat = off_the_axis(1.0, share * limit, WIDE, (-1e4, 2e4));
        match intersect_surfaces(&flat, &round, tol()) {
            Ok(found) if solved => assert_eq!(found.curves().len(), 2, "{found:?}"),
            Err(IntersectError::ToleranceNotMet { .. }) if !solved => {}
            other => panic!("{share}: {other:?}"),
        }
    }
    // A wall that misses the cylinder is nothing however little it leans: here
    // the tilt over the height is past the tolerance, and the ellipse is one
    // that would be refused.
    let flat = off_the_axis(10.0, 0.5 * limit, WIDE, (-1e4, 2e4));
    assert!(solve(&flat, &round, tol()).is_empty());
}

#[test]
fn an_ellipse_too_long_for_its_p_curve_is_a_typed_error() {
    let flat = off_the_axis(5e3, 1e-7, (-1e4, 1e4), (-10.0, 2e3));
    let round = round_of(1e4, ParameterRange::FULL_TURN, (0.0, 1e3));
    let error = intersect_surfaces(&flat, &round, tol()).unwrap_err();
    assert!(
        matches!(error, IntersectError::ToleranceNotMet { .. }),
        "{error:?}"
    );
}

// The plane's cut reaches `r tan(angle)` to each side of its height on the
// axis, and the circle is at an end of the cylinder while the cut reaches it.
#[test]
fn a_circle_past_an_end_by_the_tilt_is_at_that_end() {
    let angle = (tol().linear() / 8.0).asin();
    let reach = 2.0 * angle.tan();
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    for (end, out) in [(3.0, 1.0), (0.0, -1.0)] {
        let flat = tilted(angle, end + out * 0.999 * reach, WIDE, WIDE);
        let result = checked(&flat, &round);
        let curve = only_curve(&result);
        assert!(is_circle(curve) && curve.closed);
        assert!(curve.error <= tol().linear(), "{}", curve.error);
        assert!(samples(curve).iter().all(|p| (p.z - end).abs() < 1e-12));

        let flat = tilted(angle, end + out * 1.001 * reach, WIDE, WIDE);
        let result = solve(&flat, &round, tol());
        assert!(result.is_empty(), "{end}: {result:?}");
        // Within the tolerance, though, as for a line just outside a patch.
        let options = CheckOptions::default();
        let found = intersection_violations(&flat, &round, &result, tol(), &options);
        assert!(
            matches!(found.first(), Some(Violation::BranchMissing { .. })),
            "{found:?}"
        );
    }
}

/// The exact numbers make every sum exact: the plane's distance from the
/// origin and its largest parameter, 8, and the cylinder's radius, 4, and
/// largest height, 16, sum to `z + 28`, and `64 eps` of that is between 176
/// and 178 times 2^-48.
#[test]
fn a_circle_past_an_end_by_the_rounding_is_at_that_end() {
    let step = 2.0_f64.powi(-48);
    let round = round_of(4.0, ParameterRange::FULL_TURN, (0.0, 16.0));
    for (past, found) in [(174.0, 1), (176.0, 1), (178.0, 0)] {
        let flat = level(16.0 + past * step, (-8.0, 8.0), (-8.0, 8.0));
        let result = solve(&flat, &round, tol());
        assert_eq!(result.curves().len(), found, "{past}: {result:?}");
        assert!(result.points().is_empty(), "{past}: {result:?}");
    }
}

#[test]
fn a_circle_past_the_edge_of_the_plane_by_the_rounding_touches_it() {
    let step = 2.0_f64.powi(-50);
    let round = round_of(4.0, ParameterRange::FULL_TURN, (0.0, 16.0));
    // The sum is 9 + 4 + 16 = 29, and `64 eps` of it is 464 times 2^-50.
    for (past, found) in [(463.0, 1), (464.0, 1), (465.0, 0)] {
        let flat = level(1.0, (4.0 + past * step, 8.0), (-8.0, 8.0));
        let result = solve(&flat, &round, tol());
        assert_eq!(result.points().len(), found, "{past}: {result:?}");
        assert!(result.curves().is_empty(), "{past}: {result:?}");
    }
}

#[test]
fn an_arc_shorter_than_the_tolerance_is_a_point() {
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    for (share, curve) in [(0.999, false), (1.001, true)] {
        // The arc is `share` of the tolerance long.
        let half = share * BINARY / 4.0;
        let flat = level(1.0, (2.0 * half.cos(), 5.0), WIDE);
        let result = solve(&flat, &round, binary_tol());
        assert_eq!(result.curves().len(), usize::from(curve), "{result:?}");
        assert_eq!(result.points().len(), usize::from(!curve), "{result:?}");
        for point in result.points() {
            assert_eq!(point.kind, PointKind::Isolated);
            assert!((point.point - Point3::new(2.0, 0.0, 1.0)).length() < 1e-9);
        }
    }
}

#[test]
fn a_turn_short_of_whole_by_less_than_the_tolerance_is_closed() {
    let flat = level(1.0, WIDE, WIDE);
    for (share, closed) in [(0.999, true), (1.001, false)] {
        // The chord over the gap in the turn is `share` of the tolerance.
        let gap = share * BINARY / 2.0;
        let round = round_of(2.0, range(gap, TAU), (0.0, 3.0));
        let result = solve(&flat, &round, binary_tol());
        let curve = only_curve(&result);
        assert_eq!(curve.closed, closed, "{share}");
        assert!((curve.curve.domain().length() - (TAU - gap)).abs() < 1e-9);
    }
}

/// The plane through the origin with the normal `(x, 0, z)`.
fn through_origin(x: f64, z: f64) -> Plane {
    plane(frame([0.0; 3], [x, 0.0, z], [z, 0.0, -x]), WIDE, WIDE)
}

#[test]
fn a_ring_shorter_than_the_tolerance_is_solved_up_to_45_degrees_from_square() {
    let step = 2.0_f64.powi(-20);
    let ring = round_of(2.0, ParameterRange::FULL_TURN, (0.0, BINARY * (1.0 - 1e-9)));
    for (x, z, solved) in [
        (1.0, 1.0 + step, true),
        (1.0, 1.0, true),
        (1.0, 1.0 - step, false),
        (1.0, 0.0, false),
    ] {
        let result = intersect_surfaces(&through_origin(x, z), &ring, binary_tol());
        match result {
            Ok(found) if solved => assert!(!found.is_empty(), "{z}: {found:?}"),
            Err(IntersectError::UnsupportedSurface) if !solved => {}
            other => panic!("{x} {z}: {other:?}"),
        }
    }
    // Exactly the tolerance is tall enough to lie along.
    let tall = round_of(2.0, ParameterRange::FULL_TURN, (0.0, BINARY));
    let found = solve(&through_origin(1.0, 0.0), &tall, binary_tol());
    assert_eq!(found.curves().len(), 2, "{found:?}");
}

#[test]
fn a_cylinder_thinner_than_the_tolerance_has_no_circle() {
    let flat = level(1.0, WIDE, WIDE);
    let thin = round_of(BINARY * (1.0 - 1e-9), ParameterRange::FULL_TURN, (0.0, 3.0));
    let leaning = tilted(0.5, 1.0, WIDE, WIDE);
    for flat in [&flat, &leaning] {
        assert_eq!(
            intersect_surfaces(flat, &thin, binary_tol()).unwrap_err(),
            IntersectError::UnsupportedSurface
        );
    }
    let round = round_of(BINARY, ParameterRange::FULL_TURN, (0.0, 3.0));
    assert!(is_circle(only_curve(&solve(&flat, &round, binary_tol()))));
}

#[test]
fn a_plane_exactly_along_the_axis_still_gives_lines() {
    let wall = through_origin(FRAC_PI_2.sin(), 0.0);
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    let result = checked(&wall, &round);
    assert_eq!(result.curves().len(), 2, "{result:?}");
    assert!(
        result
            .curves()
            .iter()
            .all(|c| !is_circle(c) && !is_ellipse(c))
    );
}

/// The plane through the y axis that leans `lean` off the z axis, `u` along y
/// from `from`.
fn wall_from(lean: f64, from: f64) -> Plane {
    let (sin, cos) = lean.sin_cos();
    let f = frame([0.0; 3], [cos, 0.0, sin], [0.0, 1.0, 0.0]);
    plane(f, (from, 40.0), (-4e4, 4e4))
}

/// The point at the height `z` of the cylinder's side that faces +y, on
/// `wall_from`: x = -z tan(lean) there.
fn on_the_silhouette(radius: f64, lean: f64, z: f64) -> Point3 {
    let x = -z * lean.tan();
    Point3::new(x, ((radius - x) * (radius + x)).sqrt(), z)
}

/// Near-axis walls whose edge is at the cylinder's silhouette, each as the
/// radius, the tilt and the cylinder's heights. The ellipse is so long that an
/// edge less than the tolerance inside the silhouette holds hundreds of
/// millimetres of it.
const SILHOUETTES: [(f64, f64, (f64, f64)); 4] = [
    (10.0, 1.1e-5, (-3600.0, 3600.0)),
    (10.0, 1.1e-5, (-500.0, 2e4)),
    (10.0, 1.1e-5, (-2e4, 2e4)),
    (1.0, 2.8e-5, (-440.0, 440.0)),
];

/// The wall, the cylinder and the ends of the arc that `y >= from` keeps,
/// where the edge is `0.99` of the tolerance inside the silhouette.
fn at_the_silhouette(
    radius: f64,
    lean: f64,
    heights: (f64, f64),
) -> (Plane, Cylinder, [Point3; 2]) {
    let from = radius - 0.99 * tol().linear();
    let depth = radius - from;
    // |x| <= sqrt(depth (2 radius - depth)) is where y >= from.
    let end = (depth * (2.0 * radius - depth)).sqrt() / lean.tan();
    let ends = [heights.0.max(-end), heights.1.min(end)];
    let round = round_of(radius, ParameterRange::FULL_TURN, heights);
    let ends = ends.map(|z| on_the_silhouette(radius, lean, z));
    (wall_from(lean, from), round, ends)
}

#[test]
fn a_wall_at_the_silhouette_of_a_long_ellipse_cuts_it_where_its_edge_is() {
    for (radius, lean, heights) in SILHOUETTES {
        let (wall, round, ends) = at_the_silhouette(radius, lean, heights);
        for (first, second) in [
            (&wall as &dyn Surface, &round as &dyn Surface),
            (&round, &wall),
        ] {
            let result = solve(first, second, tol());
            assert_same_ends(&all_ends(&result), &[ends], tol().linear());
            let curve = only_curve(&result);
            assert!(!curve.closed && curve.error <= tol().linear(), "{curve:?}");
            for p in samples(curve) {
                assert!(p.y > wall.u_domain().start() - tol().linear(), "{p:?}");
            }
        }
    }
}

// An end of such an arc moves by millions of times what the edge of the wall is
// rounded by, so it is held to ten times the tolerance, not to the tolerance.
#[test]
fn a_moved_wall_at_the_silhouette_keeps_its_arc() {
    let mut rng = Rng::new(1326);
    for (radius, lean, heights) in SILHOUETTES {
        let (wall, round, ends) = at_the_silhouette(radius, lean, heights);
        for case in 0..25 {
            let m = rng.motion();
            let (wall, round) = (wall.moved(&m).unwrap(), round.moved(&m).unwrap());
            let result = solve(wall.as_ref(), round.as_ref(), tol());
            let ends = ends.map(|p| m.apply_point(p).unwrap());
            assert_eq!(result.curves().len(), 1, "{radius} {case}: {result:?}");
            assert_same_ends(&all_ends(&result), &[ends], 10.0 * tol().linear());
        }
    }
}

#[test]
fn a_wall_just_past_the_silhouette_touches_it_in_a_point() {
    let (radius, lean) = (10.0, 1.1e-5);
    for heights in [(-150.0, 150.0), (-2e4, 2e4)] {
        let round = round_of(radius, ParameterRange::FULL_TURN, heights);
        for (share, points) in [(0.5, 1), (0.99, 1), (1.01, 0)] {
            let wall = wall_from(lean, radius + share * tol().linear());
            let result = solve(&wall, &round, tol());
            assert!(result.curves().is_empty(), "{share}: {result:?}");
            assert_eq!(result.points().len(), points, "{share}: {result:?}");
            for point in result.points() {
                let off = point.point - Point3::new(0.0, radius, 0.0);
                assert!(off.length() < 1e-6, "{point:?}");
            }
        }
    }
}

// A held circle is off the plane by up to `2 r sin a`, which is under the
// tolerance for every circle: the bound of its p-curve has to be as close.
#[test]
fn a_held_circle_is_returned_up_to_the_tilt_that_makes_it_an_ellipse() {
    for radius in [0.01, 2.0, 100.0, 1e4] {
        let wide = (-2.0 * radius, 2.0 * radius);
        let round = round_of(radius, ParameterRange::FULL_TURN, (0.0, 3.0));
        for share in [0.999, 0.999_999_9] {
            let angle = (share * tol().linear() / (2.0 * radius)).asin();
            let reach = radius * angle.tan();
            for (end, out) in [(3.0, 1.0), (0.0, -1.0)] {
                for past in [0.9999, 1.0] {
                    let flat = tilted(angle, end + out * past * reach, wide, wide);
                    let result = solve(&flat, &round, tol());
                    let curve = only_curve(&result);
                    assert!(is_circle(curve) && curve.closed, "{radius} {share}");
                    assert!(curve.error <= tol().linear(), "{}", curve.error);
                    assert!(samples(curve).iter().all(|p| (p.z - end).abs() < 1e-12));
                }
            }
        }
    }
}

// The circle that stands for a slightly tilted cut is within `r a^2` of it in
// the plane: a patch that the cut meets meets the circle too.
#[test]
fn a_circle_for_a_tilted_cut_meets_what_the_cut_meets() {
    let (radius, angle): (f64, f64) = (3.0, 1.6e-6);
    let round = round_of(radius, ParameterRange::FULL_TURN, (0.0, 3.0));
    // The cut reaches `u = r / cos a`, where this patch starts.
    let flat = tilted(angle, 1.5, (radius / angle.cos(), 5.0), WIDE);
    let result = solve(&flat, &round, tol());
    assert!(result.curves().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
    // And the circle reaches `u = r cos a`: a patch that ends there, or by
    // less than `r a^2` short of it, holds all of the cut's circle.
    let flat = tilted(angle, 1.5, (-5.0, radius * angle.cos() - 2e-12), WIDE);
    let result = solve(&flat, &round, tol());
    let curve = only_curve(&result);
    assert_eq!(curve.curve.domain(), ParameterRange::FULL_TURN);
}

// Two edges of the patch meet on the cut, which the circle misses by `r a^2`:
// rounding where two cuts meet is at least that.
#[test]
fn a_circle_for_a_tilted_cut_keeps_a_contact_at_a_corner() {
    let (radius, angle): (f64, f64) = (3.0, 1.6e-6);
    let round = round_of(radius, ParameterRange::FULL_TURN, (0.0, 3.0));
    let (sin, cos) = FRAC_PI_4.sin_cos();
    let corner = (radius * cos / angle.cos(), radius * sin);
    let flat = tilted(angle, 1.5, (corner.0, 5.0), (corner.1, 5.0));
    let result = solve(&flat, &round, tol());
    assert!(result.curves().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
}

/// The turn ends at `q`, and the patch holds the circle from just past `q`.
/// Where two cuts meet, a quarter of the rounding is allowed again: the sum of
/// the plane's distance from the origin, its largest parameter, the radius and
/// the largest height is 25.25, and `16 eps` of it is what is allowed.
#[test]
fn a_corner_missed_by_the_rounding_still_touches() {
    let q = FRAC_PI_3;
    let radius = 0.25;
    let round = round_of(radius, range(0.0, q), (0.0, 16.0));
    let allowed = 16.0 * f64::EPSILON * 25.25;
    for (share, points) in [(0.9, 1), (1.1, 0)] {
        let to = radius * q.cos() - share * allowed;
        let flat = level(1.0, (-8.0, to), (-8.0, 8.0));
        let result = solve(&flat, &round, tol());
        assert!(result.curves().is_empty(), "{share}: {result:?}");
        assert_eq!(result.points().len(), points, "{share}: {result:?}");
    }
}

/// The patch holds the circle from `q` on, and the turn of the cylinder ends
/// at `q`: rounding puts the two on either side of each other.
#[test]
fn a_cut_that_meets_a_patch_at_the_end_of_the_turn_alone_keeps_its_point() {
    let mut rng = Rng::new(1327);
    for radius in [0.01, 2.0, 1e3] {
        let wide = (-2.0 * radius, 2.0 * radius);
        let q = FRAC_PI_3;
        let flat = level(1.0, (-2.0 * radius, radius * q.cos()), wide);
        // Ends a turn away round too, as an angle that is moved there rounds.
        let turns = [
            range(0.0, q),
            range(q - 1.0, q),
            range(TAU, TAU + q),
            range(q - 1.0 - TAU, q - TAU),
        ];
        for turn in turns {
            // Inside the patch from `q` on, and inside the turn up to `q`.
            let round = round_of(radius, turn, (0.0, 3.0));
            let at = Point3::new(radius * q.cos(), radius * q.sin(), 1.0);
            for case in 0..100 {
                let m = rng.motion();
                let (flat, round) = (flat.moved(&m).unwrap(), round.moved(&m).unwrap());
                let result = solve(flat.as_ref(), round.as_ref(), tol());
                assert!(result.curves().is_empty(), "{radius} {case}: {result:?}");
                let [point] = result.points() else {
                    panic!("{radius} {case}: {result:?}")
                };
                let off = point.point - m.apply_point(at).unwrap();
                assert!(off.length() < tol().linear(), "{radius} {case}");
            }
        }
    }
}

// The rounding allows a cut a little past the edge, where the arc is flat for
// hundreds of millimetres: another bound's cut in that stretch is not where the
// arc ends.
#[test]
fn an_arc_ends_at_the_edge_of_the_patch_not_at_a_later_cut_within_the_rounding() {
    let (radius, lean): (f64, f64) = (10.0, 1.1e-5);
    let from = radius - 0.001 * tol().linear();
    let depth = radius - from;
    let end = (depth * (2.0 * radius - depth)).sqrt() / lean.tan();
    let wall = wall_from(lean, from);
    // The upper height, past the arc's own end of about 40 mm.
    for height in [200.0, 500.0, 1500.0] {
        let round = round_of(radius, ParameterRange::FULL_TURN, (-500.0, height));
        let result = solve(&wall, &round, tol());
        let ends = [-end, end].map(|z| on_the_silhouette(radius, lean, z));
        assert_same_ends(&all_ends(&result), &[ends], tol().linear());
    }
}

// Past an end by up to half the tolerance is rounding, where the rounding is
// that large: a near-axis wall.
#[test]
fn a_conic_is_not_cut_up_to_half_the_tolerance_past_an_end() {
    let (radius, lean) = (10.0, 1.1e-5);
    let round = round_of(radius, ParameterRange::FULL_TURN, (-3000.0, 3000.0));
    let (sin, cos) = f64::sin_cos(lean);
    for (share, arcs) in [(0.49, 1), (0.51, 2)] {
        // `u` along y, up to `share` of the tolerance inside the silhouette.
        let f = frame([0.0; 3], [cos, 0.0, sin], [0.0, 1.0, 0.0]);
        let to = radius - share * tol().linear();
        let wall = plane(f, (0.0, to), (-4e4, 4e4));
        let result = solve(&wall, &round, tol());
        assert_eq!(result.curves().len(), arcs, "{share}: {result:?}");
        for curve in result.curves() {
            let past = samples(curve).iter().map(|p| p.y - to).fold(0.0, f64::max);
            assert!(past < tol().linear(), "{share}: {past}");
        }
    }
}

// An edge on the silhouette itself, moved: rounding puts it on either side,
// and a long ellipse has millimetres of arc within that.
#[test]
fn a_moved_wall_on_the_silhouette_keeps_its_point() {
    let mut rng = Rng::new(1328);
    for (radius, lean) in [(10.0, 1.1e-5), (1.0, 2.8e-5)] {
        let wall = wall_from(lean, radius);
        let round = round_of(radius, ParameterRange::FULL_TURN, (-2e3, 2e3));
        for case in 0..50 {
            let m = rng.motion();
            let (wall, round) = (wall.moved(&m).unwrap(), round.moved(&m).unwrap());
            let result = solve(wall.as_ref(), round.as_ref(), tol());
            assert!(result.curves().is_empty(), "{radius} {case}: {result:?}");
            assert_eq!(result.points().len(), 1, "{radius} {case}");
        }
    }
}

// `range(s, s + TAU)` often rounds to a turn a few ulps short of whole.
#[test]
fn a_turn_a_few_ulps_short_of_whole_keeps_the_whole_conic() {
    let flats = [level(1.0, WIDE, WIDE), tilted(0.5, 1.5, WIDE, WIDE)];
    for start in [0.0, 0.3, 1.0, -2.0, 5.0] {
        let mut end = start + TAU;
        for ulps in 1..=8 {
            end = end.next_down();
            let round = round_of(2.0, range(start, end), (0.0, 3.0));
            for flat in &flats {
                let result = solve(flat, &round, tol());
                let curve = only_curve(&result);
                assert!(curve.closed, "{start} {ulps}: {curve:?}");
            }
        }
    }
}

// The sum is 9 + 4 + 16 = 29, and `64 eps` of it is 464 times 2^-50.
#[test]
fn a_circle_exactly_the_rounding_past_an_end_is_not_cut() {
    let step = 2.0_f64.powi(-50);
    let round = round_of(4.0, ParameterRange::FULL_TURN, (0.0, 16.0));
    for (past, whole) in [(464.0, true), (465.0, false)] {
        let flat = level(1.0, (-8.0, 4.0 - past * step), (-8.0, 8.0));
        let result = solve(&flat, &round, tol());
        let curve = only_curve(&result);
        let domain = curve.curve.domain();
        assert_eq!(domain == ParameterRange::FULL_TURN, whole, "{past}");
    }
}

// The same sum, of which `16 eps`, 116 times 2^-50, is what a touch may come
// into the patch. An arc from that far in is about 2e-6 mm long, so the
// tolerance is under that.
#[test]
fn a_circle_exactly_the_rounding_into_a_patch_only_touches_it() {
    let step = 2.0_f64.powi(-50);
    let round = round_of(4.0, ParameterRange::FULL_TURN, (0.0, 16.0));
    for (into, points) in [(116.0, 1), (117.0, 0)] {
        let flat = level(1.0, (4.0 - into * step, 8.0), (-8.0, 8.0));
        let fine = Tolerance::new(1e-7, 1e-11).unwrap();
        let result = solve(&flat, &round, fine);
        assert_eq!(result.points().len(), points, "{into}: {result:?}");
        assert_eq!(result.curves().len(), 1 - points, "{into}: {result:?}");
    }
}

// Turned in its plane, the circle's farthest point is computed a rounding to
// either side of the edge it touches.
#[test]
fn a_touch_is_kept_however_its_farthest_point_rounds() {
    let round = round_of(4.0, ParameterRange::FULL_TURN, (0.0, 16.0));
    for case in 0..200 {
        let (sin, cos) = (f64::from(case) * 0.031).sin_cos();
        let f = frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
        let flat = plane(f, (4.0, 8.0), (-8.0, 8.0));
        let result = solve(&flat, &round, tol());
        assert!(result.curves().is_empty(), "{case}: {result:?}");
        assert_eq!(result.points().len(), 1, "{case}: {result:?}");
    }
}

/// As at the corner of a circle above, with a leaning ellipse, whose rounding
/// past an end is `16 eps * size / cos a` at a corner: twice what a touch is
/// given at 60 degrees.
#[test]
fn a_corner_of_a_leaning_ellipse_missed_by_the_rounding_still_touches() {
    let (q, angle, radius) = (FRAC_PI_3, FRAC_PI_3, 0.25_f64);
    let round = round_of(radius, range(0.0, q), (0.0, 16.0));
    let edge = radius * q.cos() / angle.cos();
    for (share, points) in [(0.9, 1), (1.2, 0)] {
        let size = |to: f64| 1.0 + to.max(8.0) + radius + 16.0;
        let allowed = 16.0 * f64::EPSILON * size(edge) / angle.cos();
        let flat = tilted(angle, 1.0, (-8.0, edge - share * allowed), (-8.0, 8.0));
        let result = solve(&flat, &round, tol());
        assert!(result.curves().is_empty(), "{share}: {result:?}");
        assert_eq!(result.points().len(), points, "{share}: {result:?}");
    }
}
