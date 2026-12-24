//! What an extrusion refuses, and each limit at, just under and just over.

use crate::extrude::{arch, at, disc, line, parabola, polygon, profile, rectangle, solid, up};
use construct::{ConstructError, Profile, ProfileCurve, extrude_circle};
use geometry::{Cylinder, GeometryError, Line, Point3, Vector3};
use kernel::{ExtrudeError, LayeredBody, LayeredError, extrude_sheet, extrude_solid};
use numeric::Tolerance;
use nurbs::{MAX_KNOT, NurbsError, NurbsSurface};
use std::f64::consts::FRAC_PI_4;
use topology::{Body, GeometricError, IdSource, MisfitKind, StableId, TopologyError};

/// Built as a solid and as a sheet, which refuse the same input.
fn extrude(
    profile: &Profile,
    vector: Vector3,
    tolerance: Tolerance,
) -> Result<LayeredBody, ExtrudeError> {
    let solid = extrude_solid(profile, vector, tolerance, IdSource::new());
    let sheet = extrude_sheet(profile, vector, tolerance, IdSource::new());
    match (&solid, &sheet) {
        (Ok(_), Ok(_)) => {}
        (Err(solid), Err(sheet)) => assert_eq!(solid, sheet),
        _ => panic!("{solid:?} {sheet:?}"),
    }
    solid
}

fn refused(profile: &Profile, vector: Vector3) -> ExtrudeError {
    extrude(profile, vector, Tolerance::default()).unwrap_err()
}

fn too_low(extent: f64) -> ExtrudeError {
    ExtrudeError::Construct(GeometryError::ExtentBelowTolerance { extent }.into())
}

/// The height between the caps, `<` the linear tolerance, is refused.
#[test]
fn a_height_at_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for outline in [rectangle(), disc(), arch()] {
        let profile = profile(outline.curves);
        for sign in [1.0, -1.0] {
            let under = limit.next_down();
            assert_eq!(refused(&profile, up(sign * under)), too_low(under));
            for height in [limit, limit.next_up()] {
                let built = extrude(&profile, up(sign * height), Tolerance::default());
                assert!(built.is_ok(), "{height} {built:?}");
            }
        }
    }
}

/// It is the height that counts and not the length, here 3 mm.
#[test]
fn a_long_vector_with_a_height_near_the_tolerance() {
    let limit = Tolerance::default().linear();
    let profile = profile(rectangle().curves);
    for sign in [1.0, -1.0] {
        let along = |height: f64| Vector3::new(3.0, 0.0, sign * height);
        let under = limit * (1.0 - 1e-6);
        assert_eq!(refused(&profile, along(under)), too_low(under));
        let over = along(limit * (1.0 + 1e-6));
        assert!(extrude(&profile, over, Tolerance::default()).is_ok());
    }
}

#[test]
fn a_vector_in_the_plane_is_refused() {
    let in_plane = ExtrudeError::Construct(ConstructError::DirectionInProfilePlane);
    for outline in [rectangle(), disc(), arch()] {
        let profile = profile(outline.curves);
        for [x, y] in [[1.0, 0.0], [0.0, -2.0], [3.0, 4.0]] {
            assert_eq!(refused(&profile, Vector3::new(x, y, 0.0)), in_plane);
        }
    }
}

/// An angle `<` the angular tolerance is in the plane, however far apart the
/// caps are. At a tolerance of an eighth of a turn the angle of (1, 0, 1) is
/// exact.
#[test]
fn an_angle_to_the_plane_at_the_angular_tolerance() {
    let tolerance = Tolerance::new(1e-5, FRAC_PI_4).unwrap();
    let profile = profile(disc().curves);
    let in_plane = ExtrudeError::Construct(ConstructError::DirectionInProfilePlane);
    for sign in [1.0, -1.0] {
        let rising = |rise: f64| Vector3::new(1.0, 0.0, sign * rise);
        let under = extrude(&profile, rising(1.0 - 1e-12), tolerance);
        assert_eq!(under.unwrap_err(), in_plane);
        for rise in [1.0, 1.0 + 1e-12] {
            assert!(extrude(&profile, rising(rise), tolerance).is_ok(), "{rise}");
        }
    }
}

#[test]
fn a_vector_without_a_direction_is_refused() {
    let none = ExtrudeError::Construct(GeometryError::InvalidDirection.into());
    let profile = profile(rectangle().curves);
    assert_eq!(refused(&profile, Vector3::ZERO), none);
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(refused(&profile, Vector3::new(0.0, bad, 1.0)), none);
    }
}

#[test]
fn a_profile_with_holes_is_refused() {
    let tolerance = Tolerance::default();
    let square = |x: f64| polygon(&[at(x, 1.0), at(x + 1.0, 1.0), at(x + 1.0, 2.0), at(x, 2.0)]);
    for holes in 0..3 {
        let inner = [0.5, 2.0].map(square).into_iter().take(holes).collect();
        let outer = rectangle().curves;
        let profile = Profile::new(outer, inner, tolerance.angular(), tolerance).unwrap();
        // Holes come before a bad vector.
        for vector in [up(1.0), Vector3::ZERO] {
            let error = extrude(&profile, vector, tolerance).err();
            let refused =
                matches!(error, Some(ExtrudeError::Holes { count, .. }) if count == holes);
            assert_eq!(refused, holes > 0, "{error:?}");
        }
    }
}

fn side_surface<T: 'static>(built: &LayeredBody) -> bool {
    let mut faces = built.body().faces().iter();
    faces.any(|(_, face)| face.surface().as_any().is::<T>())
}

/// A cylinder that stands for a push slightly off its axis is off by up to its
/// deviation. `<` the linear tolerance it stays one; otherwise the side is the
/// exact spline.
#[test]
fn a_cylinder_as_far_off_as_the_linear_tolerance() {
    let vector = Vector3::new(0.003, 0.0, 10.0);
    let [ProfileCurve::Circle(circle)] = disc().curves[..] else {
        unreachable!("the disc is one circle")
    };
    let loose = Tolerance::new(1e-5, 1e-3).unwrap();
    let deviation = extrude_circle(&circle, vector, vector.length(), loose)
        .unwrap()
        .deviation;
    assert!((deviation - 0.003).abs() < 1e-6);
    let profile = profile(disc().curves);
    for (linear, round) in [
        (deviation.next_down(), false),
        (deviation, false),
        (deviation.next_up(), true),
    ] {
        let tolerance = Tolerance::new(linear, 1e-3).unwrap();
        let built = extrude(&profile, vector, tolerance).unwrap();
        assert_eq!(side_surface::<Cylinder>(&built), round, "{linear}");
        assert_eq!(side_surface::<NurbsSurface>(&built), !round, "{linear}");
    }
}

/// Curves that meet only within the tolerance still make a valid body, and the
/// same profile is refused by a finer tolerance than it was made with.
#[test]
fn a_gap_in_the_profile() {
    let gap = 9e-6;
    let mut curves = rectangle().curves;
    let short = Line::between(at(0.0, 3.0), at(0.0, gap), Tolerance::default());
    curves[3] = ProfileCurve::Line(short.unwrap());
    let profile = profile(curves);
    for vector in [up(5.0), up(-5.0), Vector3::new(1.0, 2.0, 3.0)] {
        assert!(extrude(&profile, vector, Tolerance::default()).is_ok());
        let finer = |linear| extrude(&profile, vector, Tolerance::new(linear, 1e-11).unwrap());
        assert!(finer(gap * 1.001).is_ok());
        let error = finer(gap * 0.999).unwrap_err();
        let off = matches!(
            error,
            ExtrudeError::Invalid { error: GeometricError::Misfit(misfit), .. }
                if misfit.kind == MisfitKind::VertexOffCurve
        );
        assert!(off, "{error:?}");
    }
}

/// The error names the edge of the outer loop whose side cannot be made.
#[test]
fn a_side_that_cannot_be_made() {
    // A spline's parameter stops at `MAX_KNOT`, and so does its length.
    let tall = profile(arch().curves);
    assert!(extrude(&tall, up(MAX_KNOT), Tolerance::default()).is_ok());
    let error = refused(&tall, up(MAX_KNOT.next_up()));
    assert!(matches!(
        error,
        ExtrudeError::Side {
            segment: 1,
            error: ConstructError::Nurbs(_),
            ..
        }
    ));

    // Bent by 20 tolerances seen from above, and by less than one seen from
    // low down.
    let mut curves = rectangle().curves;
    curves[2] = parabola([at(4.0, 3.0), at(2.0, 3.0002), at(0.0, 3.0)]);
    let bent = profile(curves);
    solid(&bent, up(1.0));
    let error = refused(&bent, Vector3::new(0.0, 10.0, 0.1));
    assert!(matches!(
        error,
        ExtrudeError::Side {
            segment: 2,
            error: ConstructError::DirectionInProfilePlane,
            ..
        }
    ));
}

/// Whether edge `side` sweeps a side that is refused as flat. Anything else has
/// to be a valid body.
fn is_flat(curves: Vec<ProfileCurve>, vector: Vector3, side: usize) -> bool {
    match extrude(&profile(curves), vector, Tolerance::default()) {
        Ok(_) => false,
        Err(ExtrudeError::Side {
            segment,
            error: ConstructError::DirectionInProfilePlane,
            ..
        }) if segment == side => true,
        Err(error) => panic!("{error:?}"),
    }
}

/// Seen along the push, the parabola's middle pole is `width` from the line
/// through the other two. `<` the linear tolerance is refused. The parabola is
/// bent by 6 mm in its own plane. Here and in the next two tests every number
/// that is compared is exact.
#[test]
fn a_bent_side_seen_as_a_line_at_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let (start, end) = (at(0.0, 0.0), at(4.0, 0.0));
    for (width, flat) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        let bent = parabola([end, Point3::new(2.0, width, -6.0), start]);
        let curves = vec![line(start, end), bent];
        for push in [up(1000.0), up(-1000.0)] {
            assert_eq!(is_flat(curves.clone(), push, 1), flat, "{width} {push:?}");
        }
    }
}

/// A straight spline pushed almost along itself: seen along the push, its far
/// end is `reach` from its start. `<` the linear tolerance is refused, and from
/// there on it is a strip. At the limit the caps of this 4 by 3 mm rectangle,
/// pushed 1 m, are 0.0025 mm apart.
#[test]
fn a_straight_side_pushed_along_itself_at_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for (reach, flat) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        let corner = |x: f64, y: f64| Point3::new(x * reach, y, x * 4.0);
        let [a, b, c, d] = [
            corner(0.0, 0.0),
            corner(1.0, 0.0),
            corner(1.0, -3.0),
            corner(0.0, -3.0),
        ];
        let straight = parabola([a, corner(0.5, 0.0), b]);
        let curves = vec![straight, line(b, c), line(c, d), line(d, a)];
        for push in [up(1000.0), up(-1000.0)] {
            assert_eq!(is_flat(curves.clone(), push, 0), flat, "{reach} {push:?}");
        }
    }
}

/// Both are seen as a line, by a push at 45 degrees to the plane. A spline whose
/// middle pole is `<` the linear tolerance from the line through its ends is
/// straight and sweeps a strip. From there on it is bent and refused.
#[test]
fn a_side_as_bent_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for (bend, flat) in [
        (limit.next_down(), false),
        (limit, true),
        (limit.next_up(), true),
    ] {
        let mut curves = rectangle().curves;
        curves[0] = parabola([at(0.0, 0.0), at(2.0, -bend), at(4.0, 0.0)]);
        for rise in [1.0, -1.0] {
            let push = Vector3::new(0.0, 1.0, rise);
            assert_eq!(is_flat(curves.clone(), push, 0), flat, "{bend} {push:?}");
        }
    }
}

/// Seen along the push, a control point of a curved side has to be the linear
/// tolerance or more from the line through the first control point and the one
/// farthest from it, however far apart the caps are. That holds for a circle too.
/// For a push in x, the disc's largest such distance is 8 mm times the sine of
/// the angle. Exactly at the limit, rounding decides.
#[test]
fn a_circle_pushed_at_a_low_angle() {
    let limit = Tolerance::default().linear() / 8.0 * 1000.0;
    let (round, flat) = (profile(disc().curves), profile(rectangle().curves));
    for sign in [1.0, -1.0] {
        let along = |height: f64| Vector3::new(1000.0, 0.0, sign * height);
        let under = along(limit * (1.0 - 1e-6));
        let error = refused(&round, under);
        assert!(
            matches!(
                error,
                ExtrudeError::Side {
                    segment: 0,
                    error: ConstructError::DirectionInProfilePlane,
                    ..
                }
            ),
            "{error:?}"
        );
        assert!(extrude(&flat, under, Tolerance::default()).is_ok());
        solid(&round, along(limit * (1.0 + 1e-6)));
    }
}

/// Within the angular tolerance of the axis, but too far for a cylinder: the side
/// is a spline, whose length stops at `MAX_KNOT`. Along the axis it is a cylinder
/// of any length.
#[test]
fn a_long_push_slightly_off_the_axis() {
    let round = profile(disc().curves);
    let off = |length: f64| Vector3::new(1.02e-5, 0.0, length);
    assert!(side_surface::<NurbsSurface>(&solid(
        &round,
        off(MAX_KNOT * (1.0 - 1e-9))
    )));
    let over = MAX_KNOT * (1.0 + 1e-9);
    let error = refused(&round, off(over));
    assert!(
        matches!(
            error,
            ExtrudeError::Side {
                segment: 0,
                error: ConstructError::Nurbs(NurbsError::KnotOutOfRange { .. }),
                ..
            }
        ),
        "{error:?}"
    );
    assert!(side_surface::<Cylinder>(&solid(&round, up(over))));
}

/// A source with `left` IDs to give out: loading a record skips past its last.
fn source_with(left: u64) -> IdSource {
    let mut record = Body::new(IdSource::new()).record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    Body::from_record(&record, source.clone(), Tolerance::default()).unwrap();
    source
}

#[test]
fn a_source_that_runs_out_of_ids() {
    let profile = profile(rectangle().curves);
    let out = ExtrudeError::Layered(LayeredError::Topology(TopologyError::IdsExhausted));
    for extrude in [extrude_solid, extrude_sheet] {
        for vector in [up(5.0), up(-5.0)] {
            let extrude = |ids| extrude(&profile, vector, Tolerance::default(), ids);
            let fresh = IdSource::new();
            extrude(fresh.clone()).unwrap();
            let needed = fresh.last().unwrap().get();
            assert!(extrude(source_with(needed)).is_ok());
            for left in [0, 1, needed - 1] {
                assert_eq!(extrude(source_with(left)).unwrap_err(), out, "{left}");
            }
        }
    }
}

#[test]
fn errors_say_what_is_wrong() {
    let flat = profile(rectangle().curves);
    let in_plane = refused(&flat, Vector3::new(1.0, 0.0, 0.0));
    assert_eq!(
        in_plane.to_string(),
        ConstructError::DirectionInProfilePlane.to_string()
    );
    let error = refused(&profile(arch().curves), up(2.0 * MAX_KNOT));
    assert!(error.to_string().starts_with("side 1: "), "{error}");
}
