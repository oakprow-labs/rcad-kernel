//! What a ring refuses, and each limit at, just under and just over. The full turn
//! itself, and an edge as far from the axis as the linear tolerance, are in
//! revolve_boundaries.rs.

use crate::extrude::{arc, assert_volume, at, counts, parabola, profile};
use crate::extrude_holes::genus;
use crate::extrude_holes_boundaries::source_with;
use crate::revolve::{Axis, upright, washer};
use crate::revolve_boundaries::{assert_short, assert_touches, construct_error, refused, revolve};
use crate::revolve_on_axis::check_valid_with;
use crate::revolve_ring::{assert_volume_and_error, integral_along, teardrop};
use crate::revolve_spline_sides::{check_part, check_ring};
use construct::{ConstructError, Profile, ProfileCurve};
use geometry::{GeometryError, ParameterRange, Point3, RigidTransform};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_kernel::{LayeredBody, LayeredError, RevolveError, revolve_solid};
use std::f64::consts::{PI, TAU};
use test_bodies::placements::Placements;
use topology::{GeometricError, IdSource, MisfitKind, TopologyError};

fn spline(degree: usize, knots: Vec<f64>, poles: Vec<Point3>) -> ProfileCurve {
    let weights = vec![1.0; poles.len()];
    let knots = KnotVector::new(degree, knots).unwrap();
    ProfileCurve::Spline(NurbsCurve::new(knots, poles, weights).unwrap())
}

fn assert_ring_of_a_spline(built: &LayeredBody) {
    assert_eq!(counts(built.body()), [1, 2, 1, 1, 1]);
    assert_eq!(genus(built.body()), 1);
}

/// A full turn, which is `TAU` exactly, makes a ring. Less than that is a part turn,
/// whose caps one ulp short of a full turn would meet.
#[test]
fn a_closed_spline_by_a_full_turn_and_one_ulp_either_side() {
    let closed = teardrop(1.0, 4.0);
    let profile = profile(vec![closed.curve]);
    assert_ring_of_a_spline(&revolve(&profile, TAU, Tolerance::default()).unwrap());
    let error = refused(&profile, TAU.next_down());
    assert!(
        matches!(error, RevolveError::CapsTooClose { corner: 0, .. }),
        "{error:?}"
    );
    let domain = ParameterRange::new(0.0, TAU.next_up()).unwrap();
    let exceeds = construct_error(GeometryError::ExceedsFullTurn { domain });
    assert_eq!(refused(&profile, TAU.next_up()), exceeds);
    let built = check_part(&upright(), &profile, PI, "half");
    assert_eq!(counts(built.body()), [2, 3, 3, 3, 1]);
    assert_volume_and_error(built.body(), PI * closed.moment, "half");
    let none = construct_error(ConstructError::InvalidAngle { angle: 0.0 });
    assert_eq!(refused(&profile, 0.0), none);
    let error = refused(&profile, f64::NAN);
    let not_a_number = matches!(
        error,
        RevolveError::Construct(ConstructError::InvalidAngle { angle }) if angle.is_nan()
    );
    assert!(not_a_number, "{error:?}");
}

/// Clear of the axis, splines beside one another or beside a line are turned all the
/// way as a closed one is, and so is a circle.
#[test]
fn other_curved_sides_have_no_full_turn() {
    let halves = [
        parabola([at(1.0, 0.0), at(3.0, -2.0), at(5.0, 0.0)]),
        parabola([at(5.0, 0.0), at(3.0, 2.0), at(1.0, 0.0)]),
    ];
    // Each parabola takes 2/3 of its chord of 4 times its height of 1, and the centre
    // of the two is 3 from the axis.
    let lens = profile(halves.to_vec());
    let built = check_ring(&upright(), &lens, "lens");
    assert_eq!(counts(built.body()), [2, 4, 2, 2, 1]);
    assert_volume_and_error(built.body(), TAU * 16.0, "lens");

    // The washer's moment is 4 x 2 = 8, and the parabola adds an area of
    // 2/3 x 2 x 1/2 = 2/3 whose centre is 3.2 from the axis.
    let mut bulged = upright().outline(&washer().corners);
    bulged[1] = parabola([at(3.0, 0.0), at(4.0, 1.0), at(3.0, 2.0)]);
    let built = check_ring(&upright(), &profile(bulged), "bulged");
    assert_eq!(counts(built.body()), [4, 6, 4, 6, 1]);
    assert_volume_and_error(built.body(), TAU * 152.0 / 15.0, "bulged");

    // Closed, but cut at the crease half way, which makes it the lens.
    let poles = [[1.0, 0.0], [3.0, -2.0], [5.0, 0.0], [3.0, 2.0], [1.0, 0.0]];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let creased = profile(vec![spline(
        2,
        knots,
        poles.map(|[x, y]| at(x, y)).to_vec(),
    )]);
    assert_eq!(creased.outer().sources(), [0, 0]);
    let built = check_ring(&upright(), &creased, "creased");
    assert_eq!(counts(built.body()), [2, 4, 2, 2, 1]);
    assert_volume_and_error(built.body(), TAU * 16.0, "creased");

    let circle = arc(at(3.0, 0.0), 1.0, 0.0, TAU);
    let tube = upright().solid(&profile(vec![ProfileCurve::Circle(circle)]), TAU);
    check_valid_with(&tube, 1, 0);
    assert_eq!(counts(tube.body()), [1, 2, 1, 1, 1]);
    // The disc's area is pi and its centre is 3 from the axis.
    assert_volume_and_error(tube.body(), TAU * 3.0 * PI, "tube");
}

/// The hole would be a cavity in the shape of a ring.
#[test]
fn a_ring_of_a_profile_with_holes_is_refused() {
    let tolerance = Tolerance::default();
    let outer = [[1.0, 0.0], [4.0, 0.0], [4.0, 4.0], [1.0, 4.0]];
    let hole = [[2.0, 1.0], [3.0, 1.0], [3.0, 2.0], [2.0, 2.0]];
    let [outer, hole] = [outer, hole].map(|corners| upright().outline(&corners));
    let profile = Profile::new(outer, vec![hole], tolerance.angular(), tolerance).unwrap();
    let error = refused(&profile, TAU);
    assert!(
        matches!(error, RevolveError::Holes { count: 1, .. }),
        "{error:?}"
    );
}

/// Where the profile's only corner is `<` the linear tolerance from the axis, the
/// ring would meet itself. At the tolerance it has a hole that wide.
#[test]
fn a_corner_of_a_spline_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let tip = |x: f64| profile(vec![teardrop(x, 4.0).curve]);
    for x in [0.0, limit / 2.0, limit.next_down(), -0.9 * limit] {
        assert_touches(&refused(&tip(x), TAU), 0);
    }
    for x in [limit, limit.next_up()] {
        let built = revolve(&tip(x), TAU, Tolerance::default()).unwrap();
        assert_ring_of_a_spline(&built);
        assert_volume(&built, TAU * teardrop(x, 4.0).moment, "thin hole");
    }
    for x in [-limit, -1.0] {
        let crosses = construct_error(ConstructError::ProfileCrossesAxis);
        assert_eq!(refused(&tip(x), TAU), crosses);
    }
}

/// From 3 mm out to a stretch that lies `near` from the axis, and back.
fn flat_sided(near: f64) -> Profile {
    flat_sided_off(near, 0.0)
}

/// As [`flat_sided`], with the control points of the near stretch `off` the plane of
/// the others.
fn flat_sided_off(near: f64, off: f64) -> Profile {
    let near = |y: f64| Point3::new(near, y, off);
    let poles = vec![
        at(3.0, 0.0),
        at(3.0, 2.0),
        near(2.0),
        near(0.0),
        near(-2.0),
        at(3.0, -2.0),
        at(3.0, 0.0),
    ];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0];
    profile(vec![spline(2, knots, poles)])
}

/// The area of [`flat_sided`] times the distance of its centre from the axis: by
/// Green's theorem the integral of `x^2 / 2` over `y`. Its five pieces are quadratic,
/// so this is exact.
fn flat_sided_moment(profile: &Profile) -> f64 {
    integral_along(profile, 5, |point, along| point.x * point.x / 2.0 * along.y)
}

/// No corner of this one is near the axis. The control points are what is measured,
/// and the curve reaches them here.
#[test]
fn a_spline_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for near in [0.0, limit / 2.0, limit.next_down(), -0.9 * limit] {
        assert_short(&refused(&flat_sided(near), TAU), 0, near.abs());
    }
    // More than the tolerance from the axis, but less in the profile's plane.
    let near = 0.9 * limit;
    assert_short(&refused(&flat_sided_off(near, near), TAU), 0, near);
    for near in [limit, limit.next_up(), 1.0] {
        let profile = flat_sided(near);
        let built = revolve(&profile, TAU, Tolerance::default()).unwrap();
        assert_ring_of_a_spline(&built);
        let volume = TAU * flat_sided_moment(&profile);
        assert_volume_and_error(built.body(), volume, "flat side");
    }
    let crosses = construct_error(ConstructError::ProfileCrossesAxis);
    assert_eq!(refused(&flat_sided(-limit), TAU), crosses);
}

/// About a tilted axis, rounding decides at the tolerance itself: a cylinder or a
/// ring, but never anything else. A little to either side it does not.
#[test]
fn an_edge_as_far_from_a_tilted_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let mut places = Placements::new(24, 10.0, fine).unwrap();
    let (cylinder, ring) = ([2, 3, 3, 3, 1], [4, 6, 4, 6, 1]);
    let mut found = [0, 0];
    for _ in 0..200 {
        let axis = upright().moved(&RigidTransform::new(places.general()));
        let turned = |near: f64| {
            let corners = [[near, 0.0], [3.0, 0.0], [3.0, 2.0], [near, 2.0]];
            let (profile, tolerance) = (axis.profile(&corners), Tolerance::default());
            let ids = IdSource::new();
            revolve_solid(&profile, axis.origin, axis.direction, TAU, tolerance, ids)
        };
        let count = |near| counts(turned(near).unwrap().body());
        assert_eq!(count(limit * (1.0 - 1e-6)), cylinder);
        assert_eq!(count(limit * (1.0 + 1e-6)), ring);
        match turned(limit) {
            Ok(built) => {
                let counts = counts(built.body());
                assert!([cylinder, ring].contains(&counts), "{counts:?}");
                found[usize::from(counts == ring)] += 1;
            }
            // One end of the edge is on the axis and the other is not.
            Err(error) => assert_touches_somewhere(&error),
        }
    }
    assert!(found[0] > 0 && found[1] > 0, "{found:?}");
}

fn assert_touches_somewhere(error: &RevolveError) {
    assert!(
        matches!(error, RevolveError::TouchesAxis { .. }),
        "{error:?}"
    );
}

/// A control point `<` the linear tolerance from the plane through the axis and the
/// control point farthest from it is in that plane.
#[test]
fn a_spline_as_far_from_the_plane_of_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let tip_off = |z: f64| {
        let tip = Point3::new(1.0, 0.0, z);
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let poles = vec![tip, at(5.0, -1.5), at(5.0, 1.5), tip];
        profile(vec![spline(3, knots, poles)])
    };
    let not_in_plane = construct_error(ConstructError::ProfileNotInAxisPlane);
    for sign in [1.0, -1.0] {
        let built = revolve(
            &tip_off(sign * limit.next_down()),
            TAU,
            Tolerance::default(),
        );
        assert_ring_of_a_spline(&built.unwrap());
        for z in [limit, limit.next_up(), 0.5] {
            assert_eq!(refused(&tip_off(sign * z), TAU), not_in_plane);
        }
    }
}

/// Three sides that are each square to the axis within a loose tolerance. No side
/// is a wall, so no seam is left.
#[test]
fn a_ring_of_flat_sides_alone() {
    let loose = Tolerance::new(1e-2, 1e-2).unwrap();
    let wedge = upright().profile(&[[1.0, 0.0], [3.0, 0.005], [2.0, 0.009]]);
    let built = revolve(&wedge, TAU, loose).unwrap();
    assert_eq!(counts(built.body()), [3, 3, 3, 6, 1]);
    assert_eq!(genus(built.body()), 1);
}

/// A spline whose ends meet only within the tolerance still makes a ring, and a
/// finer tolerance than its profile was made with refuses it.
#[test]
fn a_gap_where_a_spline_closes() {
    let gap = 9e-6;
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let poles = vec![at(1.0, 0.0), at(5.0, -1.5), at(5.0, 1.5), at(1.0, gap)];
    let profile = profile(vec![spline(3, knots, poles)]);
    let turned = |linear| revolve(&profile, TAU, Tolerance::new(linear, 1e-11).unwrap());
    assert_ring_of_a_spline(&turned(1e-5).unwrap());
    assert_ring_of_a_spline(&turned(gap * 1.001).unwrap());
    let error = turned(gap * 0.999).unwrap_err();
    let off = matches!(
        error,
        RevolveError::Invalid { error: GeometricError::Misfit(misfit), .. }
            if misfit.kind == MisfitKind::VertexOffCurve
    );
    assert!(off, "{error:?}");
}

/// Wherever the source runs out, in the stack or where the ring closes, the error is
/// the same.
#[test]
fn a_ring_from_a_source_that_runs_out_of_ids() {
    let out = RevolveError::Layered(LayeredError::Topology(TopologyError::IdsExhausted));
    let washer = upright().profile(&washer().corners);
    let drop = profile(vec![teardrop(1.0, 4.0).curve]);
    let Axis {
        origin, direction, ..
    } = upright();
    for profile in [washer, drop] {
        let turned =
            |ids| revolve_solid(&profile, origin, direction, TAU, Tolerance::default(), ids);
        let fresh = IdSource::new();
        turned(fresh.clone()).unwrap();
        let needed = fresh.last().unwrap().get();
        assert!(turned(source_with(needed)).is_ok());
        for left in 0..needed {
            assert_eq!(turned(source_with(left)).unwrap_err(), out, "{left}");
        }
    }
}
