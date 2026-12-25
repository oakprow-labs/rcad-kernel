//! What `sweep_solid` and `sweep_sheet` refuse, and each threshold at, just
//! under and just over: a closed path (`<` the linear tolerance is closed), a
//! profile off the square of the path (`>=` the linear tolerance is refused), a
//! corner that ends where it started (`<`), and a fold.

use crate::extrude::polygon;
use crate::sweep::{Helix, carried, options, p, profile_with, ring, s_bend, sheet, solid, v};
use construct::{ConstructError, FrameError, FrameRule, Profile, SweepStop};
use geometry::{Circle, Curve, Frame, Line, ParameterRange, Point3};
use kernel::{SweepBodyOptions, SweepError, SweepPlacement, sweep_sheet, sweep_solid};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use std::f64::consts::{FRAC_PI_2, TAU};
use topology::IdSource;

/// The error of the solid, and the sheet fails with the same one.
fn refused(
    profile: &Profile,
    path: &dyn Curve,
    options: SweepBodyOptions,
    tolerance: Tolerance,
) -> SweepError {
    let solid = sweep_solid(profile, path, options, tolerance, IdSource::new());
    let sheet = sweep_sheet(profile, path, options, tolerance, IdSource::new());
    let error = solid.expect_err("the solid is refused");
    assert_eq!(error, sheet.expect_err("the sheet is refused"));
    error
}

fn built(profile: &Profile, path: &dyn Curve, options: SweepBodyOptions, tolerance: Tolerance) {
    let made = sweep_solid(profile, path, options, tolerance, IdSource::new()).unwrap();
    made.body().validate_geometry(tolerance).unwrap();
    let made = sweep_sheet(profile, path, options, tolerance, IdSource::new()).unwrap();
    made.body().validate_geometry(tolerance).unwrap();
}

fn with_linear(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

/// About the z axis, from the x axis, anticlockwise.
fn arc(radius: f64, turn: f64) -> Circle {
    let tolerance = Tolerance::default();
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        tolerance,
    )
    .unwrap();
    let turn = ParameterRange::new(0.0, turn).unwrap();
    Circle::new(frame, radius, turn, tolerance).unwrap()
}

/// In the plane y = 0, from `near` to `far` out from the z axis, 1 high.
fn upright(near: f64, far: f64) -> Profile {
    let corners = [[near, 0.0], [far, 0.0], [far, 1.0], [near, 1.0]];
    let corners = corners.map(|[x, z]| p(x, 0.0, z));
    profile_with(polygon(&corners), vec![])
}

#[test]
fn a_closed_path_is_refused() {
    let outline = upright(1.5, 2.0);
    let options = options(carried(), 1e-6);
    let tolerance = Tolerance::default();
    let error = refused(&outline, &arc(1.0, TAU), options, tolerance);
    assert!(matches!(error, SweepError::ClosedPath { distance, .. } if distance < 1e-9));

    // A circle that stops short of closing by about 1e-4.
    let path = arc(1.0, TAU - 1e-4);
    let ends = [0.0, TAU - 1e-4].map(|u| path.evaluate(u).unwrap());
    let apart = (ends[1] - ends[0]).length();
    for linear in [apart, apart.next_down()] {
        built(&outline, &path, options, with_linear(linear));
    }
    let error = refused(&outline, &path, options, with_linear(apart.next_up()));
    assert!(matches!(error, SweepError::ClosedPath { distance, .. } if distance == apart));
}

/// A square of side 2 about the origin, tilted about the x axis so that its
/// corners are `height` out of the plane z = 0.
fn tilted(height: f64) -> Profile {
    let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let corners = corners.map(|[x, y]: [f64; 2]| p(x, y, y * height));
    profile_with(polygon(&corners), vec![])
}

#[test]
fn a_profile_that_is_not_square_to_the_path_is_refused() {
    let tolerance = Tolerance::default();
    let path = Line::between(p(0.0, 0.0, 0.0), p(0.0, 0.0, 5.0), tolerance).unwrap();
    let options = options(carried(), 1e-6);
    let limit = tolerance.linear();
    built(&tilted(limit.next_down()), &path, options, tolerance);
    for height in [limit, limit.next_up(), 0.5] {
        let error = refused(&tilted(height), &path, options, tolerance);
        assert!(
            matches!(error, SweepError::NotSquare { offset, .. } if offset == height),
            "{height}: {error:?}"
        );
    }
    // The path runs in the profile's own plane.
    let along = Line::between(p(0.0, 0.0, 0.0), p(5.0, 0.0, 0.0), tolerance).unwrap();
    let error = refused(&tilted(0.0), &along, options, tolerance);
    assert!(matches!(error, SweepError::NotSquare { offset, .. } if (offset - 1.0).abs() < 1e-9));
    // Drawn in the frame's xy plane it is always square, and off that plane it
    // is judged the same way.
    let in_frame = options.with_placement(SweepPlacement::InFrame);
    built(&tilted(0.0), &along, in_frame, tolerance);
    let error = refused(&tilted(0.5), &along, in_frame, tolerance);
    assert!(matches!(error, SweepError::NotSquare { .. }), "{error:?}");
}

/// A quarter turn of radius 10 carries a corner `near` from the z axis along a
/// quarter of a circle of radius `near`.
#[test]
fn a_corner_that_ends_where_it_started_is_refused() {
    let path = arc(10.0, FRAC_PI_2);
    // One corner near the axis, so that no other is as near to the limit.
    let corners = [[1e-3, 0.0], [10.0, 0.0], [10.0, 1.0], [2.0, 1.0]];
    let corners = corners.map(|[x, z]| p(x, 0.0, z));
    let outline = profile_with(polygon(&corners), vec![]);
    let options = options(carried(), 1e-6);
    let SweepError::CornersMeet {
        corner, distance, ..
    } = refused(&outline, &path, options, with_linear(1e-2))
    else {
        panic!("the corner is 1.4e-3 from where it started");
    };
    assert!(
        (distance - 1e-3 * 2.0_f64.sqrt()).abs() < 1e-6,
        "{distance}"
    );
    let foot = outline.outer().edges()[corner].curve();
    let foot = foot.evaluate(foot.domain().start()).unwrap();
    assert!((foot.x - 1e-3).abs() < 1e-12, "{foot:?}");
    for linear in [distance, distance.next_down()] {
        built(&outline, &path, options, with_linear(linear));
    }
    let error = refused(&outline, &path, options, with_linear(distance.next_up()));
    assert!(matches!(error, SweepError::CornersMeet { .. }), "{error:?}");
}

/// The path curves toward the z axis with radius 10. A profile that reaches it,
/// or past it, would fold over itself.
#[test]
fn a_profile_that_would_fold_is_refused() {
    let path = arc(10.0, FRAC_PI_2);
    let options = options(carried(), 1e-6);
    let tolerance = Tolerance::default();
    for near in [2e-5, 0.01] {
        built(&upright(near, 10.0), &path, options, tolerance);
    }
    // On the axis itself, the last bit decides which check sees it.
    let error = refused(&upright(0.0, 10.0), &path, options, tolerance);
    let folds = |error: &SweepError| {
        matches!(
            error,
            SweepError::Construct(ConstructError::SweepFolds { .. })
        )
    };
    let meets = matches!(error, SweepError::CornersMeet { .. });
    assert!(folds(&error) || meets, "{error:?}");
    for near in [-1e-9, -0.01, -5.0] {
        let error = refused(&upright(near, 10.0), &path, options, tolerance);
        assert!(folds(&error), "{near}: {error:?}");
    }
}

#[test]
fn a_path_with_a_corner_is_refused() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let points = vec![p(0.0, 0.0, 0.0), p(0.0, 0.0, 4.0), p(4.0, 0.0, 4.0)];
    let bent = NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap();
    let outline = profile_with(ring(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), 0.5), vec![]);
    let error = refused(
        &outline,
        &bent,
        options(carried(), 1e-6),
        Tolerance::default(),
    );
    assert!(
        matches!(
            error,
            SweepError::Construct(ConstructError::Frame(FrameError::Crease { .. }))
        ),
        "{error:?}"
    );
}

/// A corner can also be where the path stops and turns back, with no break for
/// the frames to see: out along x and back, and the cusp of a cubic. A tight
/// bend that is wider than the linear tolerance is no corner.
#[test]
fn a_path_that_turns_back_on_itself_is_refused() {
    let tolerance = Tolerance::default();
    let knots = |degree: usize| {
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        KnotVector::new(degree, knots).unwrap()
    };
    let back = vec![p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(2.0, 0.0, 0.0)];
    let back = NurbsCurve::new(knots(2), back, vec![1.0; 3]).unwrap();
    let cusp = [[0.0, 0.0], [10.0, 10.0], [0.0, 10.0], [10.0, 0.0]];
    let cusp = cusp.map(|[x, y]| p(x, y, 0.0)).to_vec();
    let cusp = NurbsCurve::new(knots(3), cusp, vec![1.0; 4]).unwrap();
    let upright = FrameRule::FixedDirection(v(0.0, 0.0, 1.0));
    for (path, along, turn) in [
        (back, v(1.0, 0.0, 0.0), 5.0 / 9.0),
        (cusp, v(1.0, 1.0, 0.0), 0.5),
    ] {
        let outline = profile_with(ring(p(0.0, 0.0, 0.0), along, 0.5), vec![]);
        for rule in [carried(), upright] {
            let error = refused(&outline, &path, options(rule, 1e-3), tolerance);
            let SweepError::Construct(ConstructError::Frame(FrameError::Crease {
                parameter,
                angle,
            })) = error
            else {
                panic!("{error:?}");
            };
            assert!((parameter - turn).abs() < 1e-3, "{parameter}");
            assert!(angle > 3.0, "{angle}");
        }
    }
    // Out and back a little to the side turns round a tip of radius d*d/29:
    // under the linear tolerance it is a corner, and over it the sweep's own
    // checks answer.
    let outline = profile_with(ring(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.5), vec![]);
    for (aside, corner) in [(0.001, true), (0.1, false)] {
        let points = vec![p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(2.0, aside, 0.0)];
        let path = NurbsCurve::new(knots(2), points, vec![1.0; 3]).unwrap();
        let error = refused(&outline, &path, options(upright, 1e-3), tolerance);
        let crease = matches!(
            error,
            SweepError::Construct(ConstructError::Frame(FrameError::Crease { .. }))
        );
        assert_eq!(crease, corner, "{aside}: {error:?}");
    }
    // Half way round a circle of radius 0.1, and on.
    let hairpin = arc(0.1, 1.5 * std::f64::consts::PI);
    let along = v(0.0, 1.0, 0.0);
    let outline = profile_with(ring(p(0.1, 0.0, 0.0), along, 0.02), vec![]);
    built(&outline, &hairpin, options(carried(), 1e-4), tolerance);
}

/// From -3 by 256 steps of a 256th of the way to -0.9 comes out one bit past it.
#[test]
fn a_path_whose_range_does_not_step_to_its_end_is_swept() {
    let tolerance = Tolerance::default();
    let turn = ParameterRange::new(-3.0, -0.9).unwrap();
    let circle = arc(2.0, TAU);
    let path = Circle::new(*circle.frame(), 2.0, turn, tolerance).unwrap();
    let (start, along) = (path.evaluate(-3.0).unwrap(), path.tangent(-3.0, tolerance));
    let outline = profile_with(ring(start, along.unwrap(), 0.5), vec![]);
    built(&outline, &path, options(carried(), 1e-4), tolerance);
}

/// A path with no frame at its start, by either rule that can lack one, and a
/// sweep that does not reach its tolerance.
#[test]
fn what_the_frames_and_the_sweep_refuse_is_passed_on() {
    let tolerance = Tolerance::default();
    let origin: Point3 = p(0.0, 0.0, 0.0);
    let outline = profile_with(ring(origin, v(0.0, 0.0, 1.0), 0.5), vec![]);
    let straight = Line::between(origin, p(0.0, 0.0, 5.0), tolerance).unwrap();
    let error = refused(
        &outline,
        &straight,
        options(FrameRule::Frenet, 1e-6),
        tolerance,
    );
    assert!(
        matches!(
            error,
            SweepError::Construct(ConstructError::Frame(FrameError::NoCurvature { .. }))
        ),
        "{error:?}"
    );
    let along = FrameRule::RotationMinimising {
        start: v(0.0, 0.0, 1.0),
    };
    let error = refused(&outline, &straight, options(along, 1e-6), tolerance);
    assert!(
        matches!(
            error,
            SweepError::Construct(ConstructError::Frame(
                FrameError::DirectionAlongTangent { .. }
            ))
        ),
        "{error:?}"
    );

    let helix = Helix::turns(2.0);
    let (start, direction) = helix.start();
    let rod = profile_with(ring(start, direction, 1.0), vec![]);
    let mut tight = options(carried(), 1e-9);
    tight.limits = tight.limits.with_max_added_sections(2);
    let error = refused(&rod, &helix, tight, tolerance);
    assert!(
        matches!(
            error,
            SweepError::Construct(ConstructError::SweepToleranceNotMet {
                reason: SweepStop::Budget,
                ..
            })
        ),
        "{error:?}"
    );
    // The same words as the errors they wrap.
    let SweepError::Construct(inner) = &error else {
        unreachable!()
    };
    assert_eq!(error.to_string(), inner.to_string());
}

/// A closed path with a corner is reported as closed, and a bent path before
/// the profile is looked at.
#[test]
fn the_errors_come_in_order() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
    let corners = [p(0.0, 0.0, 0.0), p(0.0, 0.0, 4.0), p(4.0, 0.0, 4.0)];
    let points = vec![corners[0], corners[1], corners[2], corners[0]];
    let closed = NurbsCurve::new(knots, points, vec![1.0; 4]).unwrap();
    let options = options(carried(), 1e-6);
    let tolerance = Tolerance::default();
    let error = refused(&tilted(0.5), &closed, options, tolerance);
    assert!(matches!(error, SweepError::ClosedPath { .. }), "{error:?}");
    let message = error.to_string();
    assert!(message.contains("closed"), "{message}");
}

/// Both ends of an S bend have the same direction, and it is fine.
#[test]
fn a_path_whose_ends_face_the_same_way_is_open() {
    let outline = profile_with(ring(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.5), vec![]);
    let options = options(carried(), 1e-4);
    solid(&outline, &s_bend(), options);
    sheet(&outline, &s_bend(), options);
}
