//! What a revolution refuses, and each limit at, just under and just over.

use crate::extrude::{arc, at, counts, disc, line, parabola, polygon, profile};
use crate::revolve::{Axis, upright, washer};
use crate::revolve_on_axis::{rod, two_arms};
use crate::revolve_ring::assert_volume_and_error;
use crate::revolve_spline_sides::check_part;
use construct::{ConstructError, Profile, ProfileCurve, revolve_line};
use geometry::{
    Cone, Cylinder, GeometryError, Line, ParameterRange, Point3, RigidTransform, Vector3,
};
use numeric::Tolerance;
use rcad_kernel::{LayeredBody, RevolveError, revolve_solid};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::placements::Placements;
use topology::{GeometricError, IdSource, MisfitKind};

/// Turned about the y axis.
pub fn revolve(
    profile: &Profile,
    angle: f64,
    tolerance: Tolerance,
) -> Result<LayeredBody, RevolveError> {
    let up = upright();
    let ids = IdSource::new();
    revolve_solid(profile, up.origin, up.direction, angle, tolerance, ids)
}

/// The solid, which is valid and has that many cones.
fn check_slanted(profile: &Profile, angle: f64, cones: usize) -> LayeredBody {
    check_slanted_about(&upright(), profile, angle, cones)
}

fn check_slanted_about(axis: &Axis, profile: &Profile, angle: f64, cones: usize) -> LayeredBody {
    let built = axis.solid(profile, angle);
    let body = built.body();
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();
    let faces = body.faces().iter();
    let found = faces.filter(|(_, face)| face.surface().as_any().is::<Cone>());
    assert_eq!(found.count(), cones);
    built
}

pub fn refused(profile: &Profile, angle: f64) -> RevolveError {
    revolve(profile, angle, Tolerance::default()).unwrap_err()
}

/// A rectangle from one radius to another, 2 high. Side 3 is the one nearest
/// the axis, and corners 0 and 3 are its ends.
fn rectangle(near: f64, far: f64) -> Profile {
    upright().profile(&[[near, 0.0], [far, 0.0], [far, 2.0], [near, 2.0]])
}

fn fine() -> Tolerance {
    Tolerance::new(1e-9, 1e-11).unwrap()
}

/// A profile whose lines can be shorter than its `tolerance`.
fn with_fine_lines(corners: &[[f64; 2]], tolerance: Tolerance) -> Profile {
    let next = corners.iter().cycle().skip(1);
    let outline = corners.iter().zip(next).map(|(a, b)| {
        let [a, b] = [a, b].map(|&[x, y]| at(x, y));
        ProfileCurve::Line(Line::between(a, b, fine()).unwrap())
    });
    Profile::new(outline.collect(), vec![], tolerance.angular(), tolerance).unwrap()
}

fn assert_on_axis(error: &RevolveError, side: usize) {
    let on_axis = matches!(
        error,
        RevolveError::Side { segment, error: ConstructError::ProfileOnAxis, .. }
            if *segment == side
    );
    assert!(on_axis, "{error:?}");
}

pub fn assert_unsupported(error: &RevolveError, side: usize) {
    let unsupported =
        matches!(error, RevolveError::UnsupportedSide { segment, .. } if *segment == side);
    assert!(unsupported, "{error:?}");
}

pub fn construct_error(error: impl Into<ConstructError>) -> RevolveError {
    RevolveError::Construct(error.into())
}

#[test]
fn a_full_turn_and_one_ulp_either_side() {
    let profile = upright().profile(&washer().corners);
    let built = revolve(&profile, TAU, Tolerance::default()).unwrap();
    assert_eq!(counts(built.body()), [4, 6, 4, 6, 1]);

    let over = TAU.next_up();
    let domain = ParameterRange::new(0.0, over).unwrap();
    let exceeds = GeometryError::ExceedsFullTurn { domain };
    assert_eq!(refused(&profile, over), construct_error(exceeds));

    // One ulp short, the caps are apart by far less than the tolerance.
    let error = refused(&profile, TAU.next_down());
    let RevolveError::CapsTooClose {
        corner: 0,
        distance,
        ..
    } = error
    else {
        panic!("{error:?}")
    };
    assert!((1e-16..1e-14).contains(&distance), "{distance}");
}

/// With an edge on the axis the profile can go all the way, at a full turn
/// exactly.
#[test]
fn a_full_turn_about_an_edge_and_one_ulp_either_side() {
    let profile = upright().profile(&rod().corners);
    let built = revolve(&profile, TAU, Tolerance::default()).unwrap();
    assert_eq!(counts(built.body()), [2, 3, 3, 3, 1]);

    let over = TAU.next_up();
    let domain = ParameterRange::new(0.0, over).unwrap();
    let exceeds = GeometryError::ExceedsFullTurn { domain };
    assert_eq!(refused(&profile, over), construct_error(exceeds));

    let error = refused(&profile, TAU.next_down());
    assert!(
        matches!(error, RevolveError::CapsTooClose { corner: 1, .. }),
        "{error:?}"
    );
}

/// An edge `<` the linear tolerance from the axis is gone after a full turn. At
/// the tolerance the profile is clear of the axis, and makes a ring with a hole that
/// wide.
#[test]
fn a_full_turn_of_an_edge_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for near in [0.0, limit / 2.0, limit.next_down(), -0.9 * limit] {
        let built = revolve(&rectangle(near, 3.0), TAU, Tolerance::default()).unwrap();
        assert_eq!(counts(built.body()), [2, 3, 3, 3, 1]);
        assert_eq!(radii(&built), [3.0]);
    }
    for near in [limit, limit.next_up()] {
        let built = revolve(&rectangle(near, 3.0), TAU, Tolerance::default()).unwrap();
        assert_eq!(counts(built.body()), [4, 6, 4, 6, 1]);
        assert_eq!(radii(&built), [near, 3.0]);
    }
}

pub fn assert_touches(error: &RevolveError, at: usize) {
    let touches = matches!(error, RevolveError::TouchesAxis { corner, .. } if *corner == at);
    assert!(touches, "{error:?}");
}

/// A corner `<` the linear tolerance from the axis, on no edge along it, would
/// pinch the solid of a full turn to a point there.
#[test]
fn a_profile_that_meets_the_axis_at_one_point_has_no_full_turn() {
    let limit = Tolerance::default().linear();
    let tip = |x: f64| upright().profile(&[[x, 1.0], [3.0, 0.0], [3.0, 2.0]]);
    for x in [0.0, limit / 2.0, limit.next_down()] {
        assert_touches(&refused(&tip(x), TAU), 0);
        // A part turn is built: the two cones have their apex there, where the
        // caps share it.
        let built = check_slanted(&tip(x), 1.0, 2);
        // A tip under the tolerance from the axis is put on it.
        let full = if x < limit {
            6.0
        } else {
            6.0 - x - x * x / 3.0
        };
        assert_eq!(counts(built.body()), [5, 8, 5, 5, 1], "{x:e}");
        assert_volume_and_error(built.body(), full, "tip");
    }
    for x in [limit, limit.next_up(), limit * (1.0 + 1e-12)] {
        // Clear of the axis, a full turn is a ring.
        for (angle, expected) in [(TAU, [3, 6, 3, 3, 1]), (4.0, [6, 9, 5, 5, 1])] {
            // About the axis turned the other way, the cone that is made again through
            // the ends of its line has its z reversed.
            for axis in [upright(), upright().reversed()] {
                let built = check_slanted_about(&axis, &tip(x), angle, 2);
                assert_eq!(counts(built.body()), expected, "{x:e}");
                let volume = angle * (6.0 - x - x * x / 3.0);
                assert_volume_and_error(built.body(), volume, "clear tip");
            }
        }
    }

    // Beside an edge on the axis, from corner 5 to corner 0.
    let corners = [
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 3.0],
        [0.0, 3.0],
        [1.0, 2.0],
        [0.0, 1.0],
    ];
    assert_touches(&refused(&upright().profile(&corners), TAU), 3);

    // An edge with one end on the axis meets it there and nowhere else.
    let corners = [[0.6 * limit, 0.0], [3.0, 0.0], [3.0, 2.0], [limit, 2.0]];
    assert_touches(&refused(&upright().profile(&corners), TAU), 0);
}

/// What is between two edges on the axis that do not meet would be a hollow
/// inside. A part turn leaves it open.
#[test]
fn a_full_turn_round_a_cavity_is_refused() {
    let profile = upright().profile(&two_arms().corners);
    let error = refused(&profile, TAU);
    assert!(
        matches!(error, RevolveError::Cavity { segment: 4, .. }),
        "{error:?}"
    );
    assert!(revolve(&profile, 6.0, Tolerance::default()).is_ok());
}

/// Two sides that are each square to the axis within the tolerance can meet away
/// from it. There is no wall between them then: the discs share their one edge.
#[test]
fn two_flat_sides_without_a_wall() {
    let loose = Tolerance::new(1e-2, 1e-2).unwrap();
    let profile = upright().profile(&[[0.0, 0.0], [3.0, 0.0075], [0.0, 0.015]]);
    let full = revolve(&profile, TAU, loose).unwrap();
    assert_eq!(counts(full.body()), [1, 1, 2, 2, 1]);
    let part = revolve(&profile, 2.0, loose).unwrap();
    assert_eq!(counts(part.body()), [4, 6, 4, 4, 1]);
}

/// The nearest corner decides, by the distance between its two ends: `<` the
/// linear tolerance is refused, for a small turn as for one that is nearly full.
#[test]
fn caps_as_far_apart_as_the_linear_tolerance() {
    // Corner 0 is not the nearest.
    let profile = upright().profile(&[[3.0, 0.0], [3.0, 2.0], [1.0, 2.0], [1.0, 0.0]]);
    let limit = Tolerance::default().linear();
    for turn in [|gap: f64| gap, |gap: f64| TAU - gap] {
        let under = turn(limit * (1.0 - 1e-6));
        let error = refused(&profile, under);
        let RevolveError::CapsTooClose {
            corner: 2,
            distance,
            ..
        } = error
        else {
            panic!("{error:?}")
        };
        assert!((distance / limit - 1.0).abs() < 2e-6, "{distance}");
        assert!(distance < limit);
        assert!(revolve(&profile, turn(limit * (1.0 + 1e-6)), Tolerance::default()).is_ok());

        // The same turn, by a tolerance at the distance and a step either side.
        let by = |linear| revolve(&profile, under, Tolerance::new(linear, 1e-11).unwrap());
        assert_eq!(by(distance.next_up()).unwrap_err(), error);
        for linear in [distance, distance.next_down()] {
            assert!(by(linear).is_ok(), "{linear}");
        }
    }
}

#[test]
fn an_angle_that_is_none_is_refused() {
    let profile = upright().profile(&washer().corners);
    for angle in [0.0, -0.0, -1.0, f64::NEG_INFINITY, f64::INFINITY] {
        let none = construct_error(ConstructError::InvalidAngle { angle });
        assert_eq!(refused(&profile, angle), none);
    }
    let error = refused(&profile, f64::NAN);
    assert!(matches!(
        error,
        RevolveError::Construct(ConstructError::InvalidAngle { angle }) if angle.is_nan()
    ));
}

#[test]
fn an_axis_that_is_none_is_refused() {
    let profile = upright().profile(&washer().corners);
    let about = |origin, direction| {
        let tolerance = Tolerance::default();
        // The axis comes before the angle.
        revolve_solid(&profile, origin, direction, 0.0, tolerance, IdSource::new()).unwrap_err()
    };
    let up = upright();
    for bad in [0.0, f64::NAN, f64::INFINITY] {
        let error = about(up.origin, Vector3::new(0.0, bad, 0.0));
        assert_eq!(error, construct_error(GeometryError::InvalidDirection));
    }
    for bad in [f64::NAN, f64::INFINITY] {
        let error = about(Point3::new(0.0, 0.0, bad), up.direction);
        assert_eq!(error, construct_error(GeometryError::NonFinitePoint));
    }
}

/// A corner on the axis does not move, so it does not hold the caps together:
/// here corner 1, 3 mm out, is the first that decides.
#[test]
fn caps_that_share_an_edge_are_apart_elsewhere() {
    let profile = upright().profile(&rod().corners);
    let limit = Tolerance::default().linear() / 3.0;
    for turn in [|gap: f64| gap, |gap: f64| TAU - gap] {
        let error = refused(&profile, turn(limit * (1.0 - 1e-6)));
        assert!(
            matches!(error, RevolveError::CapsTooClose { corner: 1, .. }),
            "{error:?}"
        );
        assert!(revolve(&profile, turn(limit * (1.0 + 1e-6)), Tolerance::default()).is_ok());
    }
}

/// A part turn whose caps share edge 3 of a rectangle: what is left is the outer
/// wall. The shared edge is on the axis itself, wherever the profile had it.
fn assert_shares_an_edge(built: &LayeredBody) {
    assert_eq!(counts(built.body()), [6, 9, 5, 5, 1]);
    assert_eq!(radii(built), [3.0]);
    let vertices = built.body().vertices().iter().map(|(_, v)| v.position());
    let on_axis = vertices.filter(|p| p.x == 0.0 && p.z == 0.0);
    assert_eq!(on_axis.count(), 2);
}

/// An edge `<` the linear tolerance from the axis is on it, and the caps share
/// it. At the tolerance it sweeps a thin wall.
#[test]
fn an_edge_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for angle in [FRAC_PI_2, PI, 1.5 * PI] {
        for near in [0.0, limit / 2.0, limit.next_down()] {
            let built = revolve(&rectangle(near, 3.0), angle, Tolerance::default());
            assert_shares_an_edge(&built.unwrap());
        }
        for near in [limit, limit.next_up()] {
            let built = revolve(&rectangle(near, 3.0), angle, Tolerance::default()).unwrap();
            assert_eq!(counts(built.body()), [8, 12, 6, 6, 1]);
            assert_eq!(radii(&built), [near, 3.0]);
        }
    }
    // A sixth of a turn moves the edge by its distance from the axis.
    let corner_moves_less = refused(&rectangle(limit, 3.0), PI / 3.0 * (1.0 - 1e-6));
    assert!(matches!(
        corner_moves_less,
        RevolveError::CapsTooClose { corner: 0, .. }
    ));
    let further = PI / 3.0 * (1.0 + 1e-6);
    assert!(revolve(&rectangle(limit, 3.0), further, Tolerance::default()).is_ok());
}

/// `side` is refused for a length `<` the linear tolerance: its own, or the
/// distance of its only end that near the axis.
pub fn assert_short(error: &RevolveError, side: usize, extent: f64) {
    let RevolveError::Side { segment, error, .. } = error else {
        panic!("{error:?}")
    };
    let short = GeometryError::ExtentBelowTolerance { extent };
    assert_eq!((*segment, error), (side, &short.into()));
}

/// Side 3 runs from one distance from the axis to another. The angular tolerance
/// is loose enough for it to be along the axis.
fn leaning(end: f64, start: f64) -> Result<LayeredBody, RevolveError> {
    let loose = Tolerance::new(Tolerance::default().linear(), 1e-3).unwrap();
    let corners = [[end, 0.0], [3.0, 0.0], [3.0, 2.0], [start, 2.0]];
    revolve(&upright().profile(&corners), 2.0, loose)
}

/// Side 3 is near the axis and leans, so each of its ends is at, under or over
/// the linear tolerance from the axis on its own. Whichever end is on the axis,
/// the error names that side. With both ends there, the caps share it.
#[test]
fn an_edge_with_one_end_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for off in [limit, limit.next_up(), 1.5 * limit] {
        for on in [limit.next_down(), 0.6 * limit] {
            assert_short(&leaning(on, off).unwrap_err(), 3, on);
            assert_short(&leaning(off, on).unwrap_err(), 3, on);
        }
        for other in [limit, limit.next_up()] {
            assert!(leaning(other, off).is_ok(), "{other} {off}");
            assert!(leaning(off, other).is_ok(), "{off} {other}");
        }
    }
    assert_shares_an_edge(&leaning(limit.next_down(), 0.6 * limit).unwrap());
}

/// The same with an edge on the axis next to the one that leans away from it.
#[test]
fn an_edge_that_leaves_the_axis_beside_one_that_is_on_it() {
    let limit = Tolerance::default().linear();
    let loose = Tolerance::new(limit, 1e-3).unwrap();
    let by = |corners: [[f64; 2]; 5]| revolve(&upright().profile(&corners), 2.0, loose);
    let [foot, rim, top] = [[3.0, 0.0], [3.0, 2.0], [0.0, 2.0]];
    for off in [limit, 1.5 * limit] {
        let away = by([[off, 0.0], foot, rim, top, [0.6 * limit, 1.0]]);
        assert_short(&away.unwrap_err(), 4, 0.6 * limit);
        let back = by([[0.0, 0.0], foot, rim, [off, 2.0], [0.6 * limit, 1.0]]);
        assert_short(&back.unwrap_err(), 3, 0.6 * limit);
    }
    let on = by([[limit.next_down(), 0.0], foot, rim, top, [0.6 * limit, 1.0]]);
    assert_eq!(counts(on.unwrap().body()), [7, 10, 5, 5, 1]);
}

/// An edge from one side of the tolerance to the axis can be long enough for a
/// profile and still have its ends closer along the axis than the linear
/// tolerance (`<`), which is what is left of it.
#[test]
fn an_edge_on_the_axis_as_long_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let edge_4_of = |length: f64| {
        let corners = [
            [0.9 * limit, 0.0],
            [3.0, 0.0],
            [3.0, 2.0],
            [0.0, 2.0],
            [0.0, length],
        ];
        revolve(&upright().profile(&corners), 2.0, Tolerance::default())
    };
    let under = limit.next_down();
    let too_short = GeometryError::ExtentBelowTolerance { extent: under };
    let error = edge_4_of(under).unwrap_err();
    let RevolveError::Side { segment, error, .. } = error else {
        panic!("{error:?}")
    };
    assert_eq!((segment, error), (4, too_short.into()));
    for length in [limit, limit.next_up()] {
        assert_eq!(counts(edge_4_of(length).unwrap().body()), [7, 10, 5, 5, 1]);
    }
}

/// Sides 4 and 0 are both across the axis within a loose angular tolerance and
/// meet at corner 0, so no side along the axis is there to be named.
#[test]
fn sides_across_the_axis_that_meet_as_near_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let loose = Tolerance::new(limit, 1e-3).unwrap();
    let wedge = |tip: f64| {
        let corners = [
            [tip, 0.0],
            [3.0, 0.0],
            [3.0, 2.0],
            [2.0, 2.0],
            [2.0, 0.9 * limit],
        ];
        revolve(&upright().profile(&corners), 2.0, loose)
    };
    for tip in [0.0, 0.5 * limit, limit.next_down()] {
        assert_short(&wedge(tip).unwrap_err(), 0, tip);
    }
    for tip in [limit, limit.next_up()] {
        assert!(wedge(tip).is_ok(), "{tip}");
    }
}

/// On a tilted axis, rounding puts each end of an edge at the linear tolerance
/// on either side of it. The edge is built or named, never anything else.
#[test]
fn an_edge_at_the_linear_tolerance_from_a_tilted_axis() {
    let limit = Tolerance::default().linear();
    let mut places = Placements::new(24, 10.0, fine()).unwrap();
    let (mut built, mut one_end) = (0, 0);
    for _ in 0..300 {
        let axis = upright().moved(&RigidTransform::new(places.general()));
        let profile = axis.profile(&[[limit, 0.0], [3.0, 0.0], [3.0, 2.0], [limit, 2.0]]);
        let near = profile
            .outer()
            .sources()
            .iter()
            .position(|&source| source == 3);
        let (tolerance, ids) = (Tolerance::default(), IdSource::new());
        match revolve_solid(&profile, axis.origin, axis.direction, 2.0, tolerance, ids) {
            Ok(_) => built += 1,
            Err(RevolveError::Side { segment, error, .. }) if Some(segment) == near => {
                match error {
                    ConstructError::ProfileOnAxis => {}
                    ConstructError::Geometry(GeometryError::ExtentBelowTolerance { extent }) => {
                        assert!((extent / limit - 1.0).abs() < 1e-6, "{extent}");
                        one_end += 1;
                    }
                    other => panic!("{other:?}"),
                }
            }
            Err(other) => panic!("{other:?}"),
        }
    }
    assert!(built > 0 && one_end > 0, "{built} {one_end}");
}

/// An edge along the axis that is itself `<` the linear tolerance long is refused
/// with its own length. It takes a line made with a finer tolerance.
#[test]
fn an_edge_as_long_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    // Side 1 is short and along the axis.
    let step = |height: f64, tolerance: Tolerance| {
        let corners = [
            [1.0, 0.0],
            [3.0, 0.0],
            [3.0, height],
            [2.0, height],
            [2.0, 2.0],
            [1.0, 2.0],
        ];
        with_fine_lines(&corners, tolerance)
    };
    for made_with in [fine(), Tolerance::default()] {
        for height in [0.5 * limit, limit.next_down()] {
            let profile = step(height, made_with);
            assert_short(&refused(&profile, 2.0), 1, height);
            assert!(revolve(&profile, 2.0, fine()).is_ok());
        }
        for height in [limit, limit.next_up()] {
            let profile = step(height, made_with);
            assert!(revolve(&profile, 2.0, Tolerance::default()).is_ok());
        }
    }
}

/// The caps share an edge that is less than the tolerance from a tilted axis,
/// however little less, though its two places are up to twice that apart. On a
/// full turn it is gone.
#[test]
fn an_edge_just_inside_the_linear_tolerance_of_a_tilted_axis() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let limit = Tolerance::default().linear();
    let mut places = Placements::new(24, 10.0, fine).unwrap();
    for _ in 0..100 {
        let axis = upright().moved(&RigidTransform::new(places.general()));
        for share in [0.5, 0.99, 1.0 - 1e-6, -0.99] {
            let near = share * limit;
            let profile = axis.profile(&[[near, 0.0], [3.0, 0.0], [3.0, 2.0], [near, 2.0]]);
            for angle in [0.5, PI, 6.0] {
                let built = axis.solid(&profile, angle);
                assert_eq!(counts(built.body()), [6, 9, 5, 5, 1], "{share} {angle}");
            }
            let built = axis.solid(&profile, TAU);
            assert_eq!(counts(built.body()), [2, 3, 3, 3, 1], "{share}");
        }
    }
}

/// What is drawn on to the axis from as far as it can be is still inside the
/// domains of its planes, whichever way it is rounded.
#[test]
fn rounding_beside_the_axis_leaves_no_plane() {
    let limit = Tolerance::default().linear();
    let rectangle = |far: f64| [[limit, 0.0], [far, 0.0], [far, 2.0], [limit, 2.0]];
    // The axis is along a side of the start cap's box, and the edge the whole
    // tolerance inside that side, which is rounded at the size of the far edge.
    let shifted = (1..=200).map(|step| Axis {
        origin: Point3::new(0.1 * f64::from(step), 0.0, 0.0),
        ..upright()
    });
    assert_draws_an_edge_to_the_axis(shifted, &rectangle(300.0), 1.0);
    // So small a turn makes the plane of a flat side no wider than the edge.
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let mut places = Placements::new(31, 1.0, fine).unwrap();
    let tilted = (0..200).map(|_| upright().moved(&RigidTransform::new(places.general())));
    assert_draws_an_edge_to_the_axis(tilted, &rectangle(3.0), 1.1 * limit / 3.0);
}

/// Rounding puts the near edge of the rectangle under the tolerance for some of
/// `axes`, and at it or over for the others, where the turn is refused.
fn assert_draws_an_edge_to_the_axis(
    axes: impl Iterator<Item = Axis>,
    corners: &[[f64; 2]],
    angle: f64,
) {
    let mut shared = 0;
    for axis in axes {
        let (profile, tolerance) = (axis.profile(corners), Tolerance::default());
        let ids = IdSource::new();
        match revolve_solid(&profile, axis.origin, axis.direction, angle, tolerance, ids) {
            Ok(built) => {
                assert_eq!(counts(built.body()), [6, 9, 5, 5, 1]);
                shared += 1;
            }
            Err(RevolveError::CapsTooClose { .. }) => {}
            Err(other) => panic!("{other:?}"),
        }
    }
    assert!(shared > 50, "{shared}");
}

/// An edge can be that near to the axis and off it square to the profile's plane,
/// which its far edge, at 3 mm, decides.
#[test]
fn an_edge_on_the_axis_from_out_of_the_plane() {
    let limit = Tolerance::default().linear();
    for z in [0.5 * limit, limit.next_down(), -limit.next_down()] {
        let corners = [
            [3.0, 0.0, 0.0],
            [3.0, 2.0, 0.0],
            [0.0, 2.0, z],
            [0.0, 0.0, z],
        ];
        let corners = corners.map(|[x, y, z]| Point3::new(x, y, z));
        let profile = profile(polygon(&corners));
        for angle in [0.5, PI, 6.0] {
            let built = revolve(&profile, angle, Tolerance::default());
            assert_shares_an_edge(&built.unwrap());
        }
    }
}

/// Whether an edge is on the axis is judged where the edges start. One whose own
/// two ends are there, while the next edge starts across a gap, at the linear
/// tolerance, is left to `revolve_line`, which refuses it.
#[test]
fn a_gap_beside_an_edge_on_the_axis() {
    let limit = Tolerance::default().linear();
    let near = 0.5 * limit;
    let corners = [[near, 0.0], [3.0, 0.0], [3.0, 2.0], [near, 2.0]];
    let next_from = |start: f64| {
        let mut outline = upright().outline(&corners);
        let next = Line::between(at(start, 0.0), at(3.0, 0.0), Tolerance::default());
        outline[0] = ProfileCurve::Line(next.unwrap());
        revolve(&profile(outline), 2.0, Tolerance::default())
    };
    assert_on_axis(&next_from(limit).unwrap_err(), 3);
    assert_shares_an_edge(&next_from(limit.next_down()).unwrap());
}

/// The radii of the cylinders, smallest first.
fn radii(built: &LayeredBody) -> Vec<f64> {
    let faces = built.body().faces().iter();
    let cylinders = faces.filter_map(|(_, face)| face.surface().as_any().downcast_ref());
    let mut radii: Vec<f64> = cylinders.map(Cylinder::radius).collect();
    radii.sort_by(f64::total_cmp);
    radii
}

/// It takes a profile made with a finer tolerance to be on the axis as a whole.
#[test]
fn a_profile_within_the_tolerance_of_the_axis_is_refused() {
    let limit = Tolerance::default().linear();
    let up = upright();
    let thin = |far: f64| {
        let corners = [[1e-6, 0.0], [far, 0.0], [far, 2.0], [1e-6, 2.0]];
        with_fine_lines(&corners, fine())
    };
    let on_axis = construct_error(ConstructError::ProfileOnAxis);
    assert_eq!(refused(&thin(limit.next_down()), 1.0), on_axis);
    assert_ne!(refused(&thin(limit), 1.0), on_axis);
    let ids = IdSource::new();
    assert!(revolve_solid(&thin(limit), up.origin, up.direction, 1.0, fine(), ids).is_ok());
}

/// `<=` minus the linear tolerance is across the axis. Closer, the edge is on it:
/// by more than an ulp here, for the rounding where the lines from 3 mm out end.
#[test]
fn a_profile_across_the_axis_is_refused() {
    let limit = Tolerance::default().linear();
    let crosses = construct_error(ConstructError::ProfileCrossesAxis);
    for near in [-1.0, (-limit).next_down(), -limit] {
        assert_eq!(refused(&rectangle(near, 3.0), 1.0), crosses);
    }
    let within = rectangle(-limit * (1.0 - 1e-9), 3.0);
    assert_shares_an_edge(&revolve(&within, 1.0, Tolerance::default()).unwrap());

    // No single edge of this one crosses: two of them stop at the axis.
    let corners = [
        [-1.0, 0.0],
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 2.0],
        [0.0, 2.0],
        [-1.0, 2.0],
    ];
    assert_eq!(refused(&upright().profile(&corners), 1.0), crosses);
}

/// A corner `<` the linear tolerance from the plane through the axis and the
/// corner farthest from it is in that plane.
#[test]
fn a_plane_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let off = |z: f64| {
        let corners = [
            [3.0, 0.0, 0.0],
            [3.0, 2.0, 0.0],
            [1.0, 2.0, z],
            [1.0, 0.0, z],
        ];
        profile(polygon(&corners.map(|[x, y, z]| Point3::new(x, y, z))))
    };
    let not_in_plane = construct_error(ConstructError::ProfileNotInAxisPlane);
    for sign in [1.0, -1.0] {
        assert!(revolve(&off(sign * limit.next_down()), 1.0, Tolerance::default()).is_ok());
        for z in [limit, limit.next_up(), 0.5] {
            assert_eq!(refused(&off(sign * z), 1.0), not_in_plane);
        }
    }
    // Square to the axis.
    let flat = [[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [1.0, 2.0]];
    let flat = flat.map(|[x, z]| Point3::new(x, 0.0, z));
    assert_eq!(refused(&profile(polygon(&flat)), 1.0), not_in_plane);
}

/// In a part turn lines along the axis or across it, and splines, have a side that is
/// built.
#[test]
fn a_side_of_another_kind_is_refused() {
    // A slanted line is a cone. The area 3 has its moment 16/3 from the axis.
    let slanted = upright().profile(&[[1.0, 0.0], [3.0, 0.0], [2.0, 2.0], [1.0, 2.0]]);
    let built = check_slanted(&slanted, 1.0, 1);
    assert_eq!(counts(built.body()), [8, 12, 6, 6, 1]);
    assert_volume_and_error(built.body(), 16.0 / 3.0, "slanted");

    // A spline side is built. The washer's moment is 4 x 2 = 8, and the parabola adds
    // an area of 2/3 x 2 x 1/2 = 2/3 whose centre is 3.2 from the axis.
    let mut bulged = upright().outline(&washer().corners);
    bulged[1] = parabola([at(3.0, 0.0), at(4.0, 1.0), at(3.0, 2.0)]);
    let bulged = profile(bulged);
    let built = check_part(&upright(), &bulged, 1.0, "bulged");
    assert_eq!(counts(built.body()), [8, 12, 6, 6, 1]);
    assert_volume_and_error(built.body(), 152.0 / 15.0, "bulged");

    // A circle across the axis, after a look at the axis and the angle.
    let disc = profile(disc().curves);
    let no_angle = construct_error(ConstructError::InvalidAngle { angle: 0.0 });
    assert_eq!(refused(&disc, 0.0), no_angle);
    let crosses = construct_error(ConstructError::ProfileCrossesAxis);
    assert_eq!(refused(&disc, 1.0), crosses);
}

/// A line that is not quite along the axis, or across it, is off its cylinder or
/// plane by its deviation. `<` the linear tolerance is close enough.
#[test]
fn a_line_as_far_off_as_the_linear_tolerance() {
    let loose = Tolerance::new(1e-5, 1e-3).unwrap();
    let up = upright();
    // Side 1 leans out, and then side 2 up.
    for corners in [
        [[1.0, 0.0], [3.0, 0.0], [3.0005, 2.0], [1.0, 2.0]],
        [[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [1.0, 2.0005]],
    ] {
        let segment = if corners[2][0] > 3.0 { 1 } else { 2 };
        let outline = up.outline(&corners);
        let ProfileCurve::Line(line) = &outline[segment] else {
            unreachable!("the outline is made of lines")
        };
        let deviation = revolve_line(line, up.origin, up.direction, 1.0, loose)
            .unwrap()
            .deviation;
        assert!((deviation - 0.0005).abs() < 1e-6, "{deviation}");
        let profile = profile(outline);
        for (linear, accepted) in [
            (deviation.next_down(), false),
            (deviation, false),
            (deviation.next_up(), true),
        ] {
            let tolerance = Tolerance::new(linear, 1e-3).unwrap();
            let built = revolve(&profile, 1.0, tolerance);
            match built {
                Ok(_) => assert!(accepted, "{linear}"),
                Err(error) => {
                    assert!(!accepted, "{linear} {error:?}");
                    assert_unsupported(&error, segment);
                }
            }
        }
    }
}

#[test]
fn a_profile_with_holes_is_refused() {
    let tolerance = Tolerance::default();
    let square = |low: f64| {
        let [near, far] = [1.2, 1.6];
        upright().outline(&[[near, low], [far, low], [far, low + 0.4], [near, low + 0.4]])
    };
    for holes in 0..3 {
        let inner = [0.2, 1.2].map(square).into_iter().take(holes).collect();
        let outer = upright().outline(&washer().corners);
        let profile = Profile::new(outer, inner, tolerance.angular(), tolerance).unwrap();
        // Holes come before a bad angle.
        for angle in [1.0, 0.0] {
            let error = revolve(&profile, angle, tolerance).err();
            let refused =
                matches!(error, Some(RevolveError::Holes { count, .. }) if count == holes);
            assert_eq!(refused, holes > 0, "{error:?}");
        }
    }
}

/// Curves that meet only within the tolerance still make a valid body, and the
/// same profile is refused by a finer tolerance than it was made with.
#[test]
fn a_gap_in_the_profile() {
    let gap = 9e-6;
    let mut outline = upright().outline(&washer().corners);
    let short = Line::between(at(1.0, 2.0), at(1.0, gap), Tolerance::default());
    outline[3] = ProfileCurve::Line(short.unwrap());
    let profile = profile(outline);
    for angle in [1.0, 5.0] {
        assert!(revolve(&profile, angle, Tolerance::default()).is_ok());
        let finer = |linear| revolve(&profile, angle, Tolerance::new(linear, 1e-11).unwrap());
        assert!(finer(gap * 1.001).is_ok());
        let error = finer(gap * 0.999).unwrap_err();
        let off = matches!(
            error,
            RevolveError::Invalid { error: GeometricError::Misfit(misfit), .. }
                if misfit.kind == MisfitKind::VertexOffCurve
        );
        assert!(off, "{error:?}");
    }
}

#[test]
fn errors_say_what_is_wrong() {
    let profile = upright().profile(&washer().corners);
    let said = |angle| refused(&profile, angle).to_string();
    assert_eq!(
        said(0.0),
        ConstructError::InvalidAngle { angle: 0.0 }.to_string()
    );
    assert_eq!(
        RevolveError::ClearOfAxis.to_string(),
        "a full turn of a profile clear of the axis is not supported yet"
    );
    let tip = upright().profile(&[[0.0, 1.0], [3.0, 0.0], [3.0, 2.0]]);
    let touches = refused(&tip, TAU).to_string();
    assert!(touches.contains("corner 0"), "{touches}");
    let arms = refused(&upright().profile(&two_arms().corners), TAU).to_string();
    assert!(arms.contains("edge 4"), "{arms}");
    let close = said(1e-6);
    assert!(close.contains("corner 0"), "{close}");
    let one_end = leaning(6e-6, 1.5e-5).unwrap_err().to_string();
    assert!(one_end.starts_with("side 3: "), "{one_end}");
    let quarter = crate::extrude::profile(vec![
        line(at(0.0, 0.0), at(2.0, 0.0)),
        ProfileCurve::Circle(arc(at(0.0, 0.0), 2.0, 0.0, FRAC_PI_2)),
        line(at(0.0, 2.0), at(0.0, 0.0)),
    ]);
    // A quarter of a disc is built, as a part of half a ball.
    let built = check_slanted(&quarter, 1.0, 0);
    assert_eq!(counts(built.body()), [4, 6, 4, 4, 1]);
    assert_volume_and_error(built.body(), 8.0 / 3.0, "quarter");
    // A wall that leans out by more than the linear tolerance.
    let leaning = upright().profile(&[[1.0, 0.0], [3.0, 0.0], [3.0005, 2.0], [1.0, 2.0]]);
    let loose = Tolerance::new(1e-5, 1e-3).unwrap();
    let leans = revolve(&leaning, 1.0, loose).unwrap_err().to_string();
    assert!(leans.starts_with("side 1 "), "{leans}");
}
