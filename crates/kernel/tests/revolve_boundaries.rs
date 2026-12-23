//! What a revolution refuses, and each limit at, just under and just over.

use crate::extrude::{at, disc, parabola, polygon, profile};
use crate::revolve::{upright, washer};
use construct::{ConstructError, Profile, ProfileCurve, revolve_line};
use geometry::{Cylinder, GeometryError, Line, ParameterRange, Point3, Vector3};
use kernel::{LayeredBody, RevolveError, revolve_solid};
use numeric::Tolerance;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use topology::{GeometricError, IdSource, MisfitKind};

/// Turned about the y axis.
fn revolve(
    profile: &Profile,
    angle: f64,
    tolerance: Tolerance,
) -> Result<LayeredBody, RevolveError> {
    let up = upright();
    let ids = IdSource::new();
    revolve_solid(profile, up.origin, up.direction, angle, tolerance, ids)
}

fn refused(profile: &Profile, angle: f64) -> RevolveError {
    revolve(profile, angle, Tolerance::default()).unwrap_err()
}

/// A rectangle from one radius to another, 2 high. Side 3 is the one nearest
/// the axis, and corners 0 and 3 are its ends.
fn rectangle(near: f64, far: f64) -> Profile {
    upright().profile(&[[near, 0.0], [far, 0.0], [far, 2.0], [near, 2.0]])
}

fn assert_on_axis(error: &RevolveError, side: usize) {
    let on_axis = matches!(
        error,
        RevolveError::Side { segment, error: ConstructError::ProfileOnAxis, .. }
            if *segment == side
    );
    assert!(on_axis, "{error:?}");
}

fn assert_unsupported(error: &RevolveError, side: usize) {
    let unsupported =
        matches!(error, RevolveError::UnsupportedSide { segment, .. } if *segment == side);
    assert!(unsupported, "{error:?}");
}

fn construct_error(error: impl Into<ConstructError>) -> RevolveError {
    RevolveError::Construct(error.into())
}

#[test]
fn a_full_turn_and_one_ulp_either_side() {
    let profile = upright().profile(&washer().corners);
    assert_eq!(refused(&profile, TAU), RevolveError::FullTurn);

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

/// An edge `<` the linear tolerance from the axis is on it, which is not built
/// yet. At the tolerance it sweeps a thin wall.
#[test]
fn an_edge_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for angle in [FRAC_PI_2, PI, 1.5 * PI] {
        for near in [0.0, limit / 2.0, limit.next_down()] {
            assert_on_axis(&refused(&rectangle(near, 3.0), angle), 3);
        }
        for near in [limit, limit.next_up()] {
            let built = revolve(&rectangle(near, 3.0), angle, Tolerance::default()).unwrap();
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
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let limit = Tolerance::default().linear();
    let up = upright();
    let thin = |far: f64| {
        let corners = [[1e-6, 0.0], [far, 0.0], [far, 2.0], [1e-6, 2.0]];
        let next = corners.iter().cycle().skip(1);
        let outline = corners.iter().zip(next).map(|(a, b)| {
            let [a, b] = [a, b].map(|&[x, y]| at(x, y));
            ProfileCurve::Line(Line::between(a, b, fine).unwrap())
        });
        Profile::new(outline.collect(), vec![], fine.angular(), fine).unwrap()
    };
    let on_axis = construct_error(ConstructError::ProfileOnAxis);
    assert_eq!(refused(&thin(limit.next_down()), 1.0), on_axis);
    assert_ne!(refused(&thin(limit), 1.0), on_axis);
    let ids = IdSource::new();
    assert!(revolve_solid(&thin(limit), up.origin, up.direction, 1.0, fine, ids).is_ok());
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
    assert_on_axis(&refused(&rectangle(-limit * (1.0 - 1e-9), 3.0), 1.0), 3);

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

/// Only lines along the axis or across it have a side that is built.
#[test]
fn a_side_of_another_kind_is_refused() {
    let slanted = upright().profile(&[[1.0, 0.0], [3.0, 0.0], [2.0, 2.0], [1.0, 2.0]]);
    assert_unsupported(&refused(&slanted, 1.0), 1);

    let mut bulged = upright().outline(&washer().corners);
    bulged[1] = parabola([at(3.0, 0.0), at(4.0, 1.0), at(3.0, 2.0)]);
    assert_unsupported(&refused(&profile(bulged), 1.0), 1);

    // A circle, before any look at the axis and the angle.
    assert_unsupported(&refused(&profile(disc().curves), 0.0), 0);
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
            RevolveError::Invalid(GeometricError::Misfit(misfit))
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
    assert_eq!(said(TAU), "a full turn is not supported yet");
    let close = said(1e-6);
    assert!(close.contains("corner 0"), "{close}");
    let on_axis = refused(&rectangle(0.0, 3.0), 1.0).to_string();
    assert!(on_axis.starts_with("side 3: "), "{on_axis}");
    let slanted = upright().profile(&[[1.0, 0.0], [3.0, 0.0], [2.0, 2.0], [1.0, 2.0]]);
    let slanted = refused(&slanted, 1.0).to_string();
    assert!(slanted.starts_with("side 1 "), "{slanted}");
}
