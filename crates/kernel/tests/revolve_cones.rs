//! Slanted lines turned into cones (P4-27). Volumes and areas are by hand. The oracle
//! for counts is P4-26's body of the same profile with each slanted line given as a
//! spline of degree 1, whose surface is P4-8's.

use crate::extrude::{assert_close, at, counts, line, profile};
use crate::extrude_holes::genus;
use crate::revolve::upright;
use crate::revolve_boundaries::refused;
use crate::revolve_on_axis::check_valid_with;
use crate::revolve_poles::{assert_flux, bezier};
use crate::revolve_ring::{assert_area, assert_moved_and_inverted, assert_volume_and_error};
use crate::round_trip::round_trip_unmeasured;
use construct::{Profile, ProfileCurve};
use geometry::{Cone, Cylinder, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::NurbsSurface;
use rcad_kernel::{LayeredBody, RevolveError, revolve_solid};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use topology::{Body, IdSource};

struct Case {
    name: &'static str,
    corners: &'static [[f64; 2]],
    /// The volume and the area of the full turn.
    volume: f64,
    area: f64,
    cones: usize,
    genus: usize,
    /// The markers of a full turn.
    poles: usize,
}

fn cases() -> Vec<Case> {
    let case = |name, corners, volume, area, cones, poles| Case {
        name,
        corners,
        volume,
        area,
        cones,
        genus: 0,
        poles,
    };
    let slant = 20.0_f64.sqrt();
    vec![
        case(
            "cone",
            &[[0.0, 0.0], [3.0, 0.0], [0.0, 4.0]],
            12.0 * PI,
            24.0 * PI,
            1,
            1,
        ),
        case(
            "apex down",
            &[[0.0, 0.0], [3.0, 4.0], [0.0, 4.0]],
            12.0 * PI,
            24.0 * PI,
            1,
            1,
        ),
        case(
            "frustum",
            &[[0.0, 0.0], [3.0, 0.0], [1.0, 4.0], [0.0, 4.0]],
            52.0 * PI / 3.0,
            10.0 * PI + 4.0 * PI * slant,
            1,
            0,
        ),
        case(
            "two cones",
            &[[0.0, 0.0], [3.0, 4.0], [0.0, 8.0]],
            24.0 * PI,
            30.0 * PI,
            2,
            2,
        ),
        case(
            "tent",
            &[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 3.0]],
            20.0 * PI / 3.0,
            8.0 * PI + 2.0 * PI * 8.0_f64.sqrt(),
            1,
            1,
        ),
        Case {
            genus: 1,
            ..case(
                "ring",
                &[[1.0, 0.0], [3.0, 0.0], [2.0, 2.0], [1.0, 2.0]],
                32.0 * PI / 3.0,
                11.0 * PI + 4.0 * PI + 5.0 * PI * 5.0_f64.sqrt(),
                1,
                0,
            )
        },
    ]
}

/// The profile of `corners` with each slanted edge as a spline of degree 1.
fn as_splines(corners: &[[f64; 2]]) -> Profile {
    let next = corners.iter().cycle().skip(1);
    let edge = |(&from, &to): (&[f64; 2], &[f64; 2])| -> ProfileCurve {
        if from[0] == to[0] || from[1] == to[1] {
            line(at(from[0], from[1]), at(to[0], to[1]))
        } else {
            bezier(&[from, to])
        }
    };
    let curves = corners.iter().zip(next).map(edge).collect();
    profile(curves)
}

pub fn surfaces<S: Surface + 'static>(body: &Body) -> usize {
    let faces = body.faces().iter();
    faces
        .filter(|(_, face)| face.surface().as_any().is::<S>())
        .count()
}

pub fn markers(body: &Body) -> usize {
    let halfedges = body.halfedges().iter();
    halfedges
        .filter(|(_, h)| h.collapsed_side().is_some())
        .count()
}

/// Valid, saved and loaded, with cones for the slanted sides and the counts of the
/// spline body of the same profile.
fn check(corners: &[[f64; 2]], cones: usize, angle: f64, what: &str) -> LayeredBody {
    let axis = upright();
    let given = axis.profile(corners);
    let built = axis.solid(&given, angle);
    let oracle = axis.solid(&as_splines(corners), angle);
    let body = built.body();
    assert_eq!(counts(body), counts(oracle.body()), "{what}");
    assert_eq!(markers(body), markers(oracle.body()), "{what}");
    assert_eq!(surfaces::<Cone>(body), cones, "{what}");
    assert_eq!(surfaces::<NurbsSurface>(body), 0, "{what}");
    assert_eq!(surfaces::<NurbsSurface>(oracle.body()), cones, "{what}");
    check_valid_with(&built, given.outer().edges().len(), markers(body));
    let loaded = round_trip_unmeasured(body, Tolerance::default());
    assert_eq!(surfaces::<Cone>(&loaded), cones, "{what}");
    built
}

#[test]
fn a_full_turn_of_slanted_lines_makes_cones() {
    for case in cases() {
        let built = check(case.corners, case.cones, TAU, case.name);
        let body = built.body();
        assert_eq!(genus(body), case.genus, "{}", case.name);
        assert_eq!(markers(body), case.poles, "{}", case.name);
        assert_flux(body, case.volume, case.name);
        assert_volume_and_error(body, case.volume, case.name);
        assert_area(body, case.area, case.name);
    }
}

#[test]
fn a_part_turn_of_slanted_lines_makes_cones() {
    for case in cases() {
        for angle in [1.0, FRAC_PI_2, 4.0] {
            let what = format!("{} {angle}", case.name);
            let built = check(case.corners, case.cones, angle, &what);
            assert_flux(built.body(), case.volume * angle / TAU, &what);
        }
    }
}

#[test]
fn an_axis_the_other_way_gives_the_same_cones() {
    let axis = upright().reversed();
    for case in cases() {
        for angle in [2.0, TAU] {
            let built = axis.solid(&axis.profile(case.corners), angle);
            assert_eq!(surfaces::<Cone>(built.body()), case.cones);
            assert_flux(built.body(), case.volume * angle / TAU, case.name);
        }
    }
}

/// A part turn can meet the axis at one corner of a cone: the caps share it.
#[test]
fn a_part_turn_meets_the_axis_at_the_apex_alone() {
    let both: &[[f64; 2]] = &[[0.0, 0.0], [2.0, -1.0], [2.0, 1.0]];
    let beside_flat: &[[f64; 2]] = &[[0.0, 0.0], [2.0, 0.0], [1.0, 2.0]];
    let cases = [(both, 2, 16.0 * PI / 3.0), (beside_flat, 2, 4.0 * PI)];
    for (corners, cones, full) in cases {
        for angle in [1.0, 4.0] {
            let built = check(corners, cones, angle, "apex alone");
            assert_flux(built.body(), full * angle / TAU, "apex alone");
        }
        let given = upright().profile(corners);
        let error = refused(&given, TAU);
        assert!(matches!(error, RevolveError::TouchesAxis { .. }), "{error}");
    }
}

#[test]
fn a_cone_next_to_a_spline() {
    let curves = |slant: ProfileCurve| {
        profile(vec![
            line(at(0.0, 0.0), at(2.0, 0.0)),
            bezier(&[[2.0, 0.0], [3.0, 1.0], [2.0, 2.0]]),
            slant,
            line(at(0.0, 4.0), at(0.0, 0.0)),
        ])
    };
    let given = curves(line(at(2.0, 2.0), at(0.0, 4.0)));
    let spline = curves(bezier(&[[2.0, 2.0], [0.0, 4.0]]));
    let axis = upright();
    for angle in [1.0, TAU] {
        let built = axis.solid(&given, angle);
        let oracle = axis.solid(&spline, angle);
        let body = built.body();
        assert_eq!(counts(body), counts(oracle.body()));
        assert_eq!(surfaces::<Cone>(body), 1);
        assert_eq!(surfaces::<NurbsSurface>(body), 1);
        check_valid_with(&built, 4, markers(oracle.body()));
        let volume = oracle.body().volume(&Default::default()).unwrap();
        assert_volume_and_error(body, volume.value(), "beside a spline");
        let area = oracle.body().area(&Default::default()).unwrap();
        assert_area(body, area.value(), "beside a spline");
        round_trip_unmeasured(body, Tolerance::default());
    }
}

/// A corner of a slanted line is on the axis when it is less than the linear
/// tolerance from it (`<`).
#[test]
fn a_corner_of_a_cone_at_the_linear_tolerance_from_the_axis() {
    let limit = Tolerance::default().linear();
    let axis = upright();
    for (near, on_axis) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        let given = axis.profile(&[[near, 0.0], [3.0, 1.0], [2.0, 3.0]]);
        if on_axis {
            let error = refused(&given, TAU);
            assert!(matches!(error, RevolveError::TouchesAxis { corner: 0, .. }));
        } else {
            let built = axis.solid(&given, TAU);
            check_valid_with(&built, 3, 0);
            assert_eq!(counts(built.body()), [3, 6, 3, 3, 1], "{near:e}");
            assert_eq!(genus(built.body()), 1, "{near:e}");
            assert_eq!(surfaces::<Cone>(built.body()), 3, "{near:e}");
            // By Pappus: the area of the triangle and the mean of its radii.
            let volume = TAU * (3.5 - near) * (5.0 + near) / 3.0;
            assert_volume_and_error(built.body(), volume, "clear corner");
        }
    }
}

#[test]
fn an_apex_just_under_the_tolerance_from_the_axis_is_on_it() {
    let near = Tolerance::default().linear().next_down();
    let axis = upright();
    let built = axis.solid(&axis.profile(&[[0.0, 0.0], [3.0, 0.0], [near, 4.0]]), TAU);
    let body = built.body();
    assert_eq!(surfaces::<Cone>(body), 1);
    assert_eq!(markers(body), 1);
    let apex = body.vertices().iter();
    let apex = apex.filter(|(_, v)| v.position().y > 2.0);
    for (_, vertex) in apex {
        assert_close(vertex.position().x, 0.0, "apex");
    }
}

/// A cone next to a plane: the angle between the line and the plane is the angular
/// tolerance or a little more.
#[test]
fn a_nearly_flat_cone_makes_a_valid_solid() {
    let axis = upright();
    for rise in [2e-8, 1e-6, 1e-3] {
        let given = axis.profile(&[[0.0, 0.0], [1000.0, rise], [0.0, 1.0]]);
        for angle in [1.0, TAU] {
            let built = axis.solid(&given, angle);
            assert_eq!(surfaces::<Cone>(built.body()), 2, "{rise:e}");
            check_valid_with(&built, 3, markers(built.body()));
        }
    }
}

/// A line's end is worked out from its start, and rounding can put it at the linear
/// tolerance when the corner is under it. The corner decides, and the cone has its
/// apex there.
#[test]
fn an_apex_whose_line_rounds_away_from_the_axis_is_still_on_it() {
    let near = Tolerance::default().linear().next_down();
    let axis = upright();
    let mut rounded_away = 0;
    for k in 1..=40 {
        let (radius, height) = (f64::from(k) / 7.0, f64::from(k % 9 + 1) / 3.0);
        let given = axis.profile(&[[0.0, 0.0], [radius, 0.0], [near, height]]);
        let slant = given.outer().edges().iter().map(|edge| edge.curve());
        rounded_away += slant
            .filter(|curve| {
                let end = curve.evaluate(curve.domain().end()).unwrap();
                end.y > 0.0 && end.x >= Tolerance::default().linear()
            })
            .count();
        let built = axis.solid(&given, TAU);
        assert_eq!(markers(built.body()), 1, "{radius} {height}");
    }
    assert!(rounded_away > 0);
}

/// An axis out of the profile's plane by under the linear tolerance builds the same
/// cones as the plane holds, whichever end of a slanted line is near the axis.
#[test]
fn an_axis_a_little_out_of_the_profiles_plane_still_makes_cones() {
    let just_under = Tolerance::default().linear() * (1.0 - 1e-6);
    let cases: [(&[[f64; 2]], f64); 5] = [
        (&[[1.0, 0.0], [10.0, 2.0], [1.0, 4.0]], 5e-6),
        (&[[1.0, 0.0], [100.0, 20.0], [1.0, 40.0]], 1e-6),
        (&[[0.01, 0.0], [3.0, 1.0], [0.01, 3.0]], 1e-7),
        (&[[1e-4, 0.0], [3.0, 1.0], [2.0, 3.0]], 1e-9),
        (&[[1.0, 0.0], [10.0, 2.0], [1.0, 4.0]], just_under),
    ];
    let axis = upright();
    let origin = |offset| Point3::new(0.0, 0.0, offset);
    for (corners, offset) in cases {
        for angle in [1.0, TAU] {
            let what = format!("{corners:?} {offset:e} {angle}");
            let solid = |profile: &Profile| {
                revolve_solid(
                    profile,
                    origin(offset),
                    axis.direction,
                    angle,
                    Tolerance::default(),
                    IdSource::new(),
                )
                .unwrap_or_else(|error| panic!("{what}: {error}"))
            };
            let given = axis.profile(corners);
            let built = solid(&given);
            let oracle = solid(&as_splines(corners));
            let body = built.body();
            assert_eq!(counts(body), counts(oracle.body()), "{what}");
            assert!(surfaces::<Cone>(body) >= 2, "{what}");
            check_valid_with(&built, corners.len(), markers(oracle.body()));
            // The spline's surface and the cone differ by up to the offset.
            let volume = |body: &Body| body.volume(&Default::default()).unwrap().value();
            let (found, expected) = (volume(body), volume(oracle.body()));
            assert!(
                (found - expected).abs() < 1e-5 * expected,
                "{what}: {found} {expected}"
            );
        }
    }
}

/// A spline and a cone that share a corner on the axis have no circle there.
#[test]
fn a_spline_and_a_cone_meet_at_an_apex_of_a_part_turn() {
    let curves = |slant: ProfileCurve| {
        profile(vec![
            bezier(&[[0.0, 0.0], [1.0, -1.0], [2.0, -0.5]]),
            line(at(2.0, -0.5), at(2.0, 1.0)),
            slant,
        ])
    };
    let given = curves(line(at(2.0, 1.0), at(0.0, 0.0)));
    let spline = curves(bezier(&[[2.0, 1.0], [0.0, 0.0]]));
    let axis = upright();
    for angle in [1.0, 4.0] {
        let built = axis.solid(&given, angle);
        let oracle = axis.solid(&spline, angle);
        let body = built.body();
        assert_eq!(counts(body), counts(oracle.body()));
        assert_eq!(surfaces::<Cone>(body), 1);
        check_valid_with(&built, 3, markers(oracle.body()));
        let volume = oracle.body().volume(&Default::default()).unwrap();
        assert_volume_and_error(body, volume.value(), "apex by a spline");
        round_trip_unmeasured(body, Tolerance::default());
    }
}

/// The corners revolved about an axis that leans across the profile's plane, so
/// that it is `-offset` out of it at the height 0 and `offset` at `height`, against
/// the body of the same profile with its slanted and upright lines as splines.
fn check_skew(corners: &[[f64; 2]], offset: f64, height: f64, sides: [usize; 2]) {
    let axis = upright();
    let origin = Point3::new(0.0, 0.0, -offset);
    let direction = Vector3::new(0.0, height, 2.0 * offset);
    let given = axis.profile(corners);
    let next = corners.iter().cycle().skip(1);
    let edge = |(&from, &to): (&[f64; 2], &[f64; 2])| -> ProfileCurve {
        if from[1] == to[1] {
            line(at(from[0], from[1]), at(to[0], to[1]))
        } else {
            bezier(&[from, to])
        }
    };
    let spline = profile(corners.iter().zip(next).map(edge).collect());
    for angle in [1.0, TAU] {
        let what = format!("{corners:?} {offset:e} {angle}");
        let solid = |profile: &Profile| {
            let tolerance = Tolerance::default();
            revolve_solid(
                profile,
                origin,
                direction,
                angle,
                tolerance,
                IdSource::new(),
            )
            .unwrap_or_else(|error| panic!("{what}: {error}"))
        };
        let (built, oracle) = (solid(&given), solid(&spline));
        let body = built.body();
        assert_eq!(counts(body), counts(oracle.body()), "{what}");
        let found = [surfaces::<Cylinder>(body), surfaces::<Cone>(body)];
        assert_eq!(found, sides, "{what}");
        check_valid_with(&built, corners.len(), markers(oracle.body()));
        let volume = |body: &Body| body.volume(&Default::default()).unwrap().value();
        let (found, expected) = (volume(body), volume(oracle.body()));
        assert!(
            (found - expected).abs() < 1e-5 * expected,
            "{what}: {found} {expected}"
        );
    }
}

/// Walls of one radius whose ends are out of the profile's plane to opposite sides
/// are cylinders: the offset does not widen them.
#[test]
fn walls_skew_to_the_axis_are_cylinders() {
    for [inner, outer] in [[3.0, 4.0], [1.0, 2.0], [30.0, 40.0]] {
        let corners = [[inner, 0.0], [outer, 0.0], [outer, 10.0], [inner, 10.0]];
        for offset in [3.5e-6, 4.0e-6, 4.9e-6] {
            check_skew(&corners, offset, 10.0, [2, 0]);
        }
    }
}

#[test]
fn slanted_lines_skew_to_the_axis_are_cones_that_hold_them() {
    let corners = [[3.0, 0.0], [4.0, 0.0], [6.0, 10.0], [5.0, 10.0]];
    for offset in [3.5e-6, 4.9e-6] {
        check_skew(&corners, offset, 10.0, [0, 2]);
    }
}

/// Next to a flat cone `v` comes from the radius, which is the one in the profile's
/// plane: the whole distance from the axis would widen it by the offset.
#[test]
fn a_flat_cone_skew_to_the_axis_holds_its_small_circle() {
    let corners = [[1.2e-5, 0.0], [3.0, 1.5], [2.0, 2.0]];
    check_skew(&corners, 9.9e-6, 1000.0, [0, 3]);
}

/// A corner past the axis in the profile's plane, and yet the linear tolerance or
/// more from it: a cone ends on the axis there, which is that far off.
#[test]
fn a_cone_with_an_end_past_the_axis_in_the_profiles_plane_is_refused() {
    let axis = upright();
    let given = axis.profile(&[[-5e-6, 0.0], [3.0, 1.0], [3.0, 2.0], [-5e-6, 2.0]]);
    for angle in [4.0, TAU] {
        let found = revolve_solid(
            &given,
            Point3::new(0.0, 0.0, 9e-6),
            axis.direction,
            angle,
            Tolerance::default(),
            IdSource::new(),
        );
        assert!(
            matches!(found, Err(RevolveError::UnsupportedSide { segment: 0, .. })),
            "{angle}: {:?}",
            found.map(|_| ())
        );
    }
}

/// Across a gap the corner is clear of the axis by where the next line starts, though
/// the line that comes to it ends nearer. Its cone is not drawn to the axis.
#[test]
fn a_cone_that_ends_across_a_gap_from_a_clear_corner_has_no_apex() {
    let limit = Tolerance::default().linear();
    let (near, clear) = (0.5 * limit, 1.2 * limit);
    let curves = vec![
        line(at(clear, 1.0), at(3.0, 0.0)),
        line(at(3.0, 0.0), at(3.0, 2.0)),
        line(at(3.0, 2.0), at(near, 1.0)),
    ];
    for angle in [4.0, TAU] {
        let built = upright().solid(&profile(curves.clone()), angle);
        check_valid_with(&built, 3, 0);
        let faces = built.body().faces().iter();
        let cones = faces.filter_map(|(_, f)| f.surface().as_any().downcast_ref::<Cone>());
        let mut slopes: Vec<_> = cones.map(|cone| cone.half_angle().tan()).collect();
        slopes.sort_by(f64::total_cmp);
        assert_close(slopes[0], 3.0 - clear, "the line from the corner");
        assert_close(slopes[1], 3.0 - near, "the line to the corner");
    }
}

/// With a coarse angular tolerance, a line with an end on the axis can be along it in
/// the profile's plane. A wall there would miss the line by the tolerance or more.
#[test]
fn a_wall_with_an_end_moved_to_the_axis_is_refused() {
    let coarse = Tolerance::new(1e-5, 1e-3).unwrap();
    let (drop, offset) = (0.0135, 0.7e-5);
    for sense in [1.0, -1.0] {
        let corners = [
            [0.0, 1e-4],
            [0.7e-5, 0.0],
            [1e-5, -drop],
            [3.0, -drop / 2.0],
        ];
        let mut corners = corners.map(|[x, y]| [x, sense * y]);
        if sense < 0.0 {
            corners.reverse();
        }
        let given = upright().profile(&corners);
        let direction = Vector3::new(0.0, sense * drop, 2.0 * offset);
        let origin = Point3::new(0.0, 0.0, offset);
        for angle in [4.0, TAU] {
            let found = revolve_solid(&given, origin, direction, angle, coarse, IdSource::new());
            assert!(
                matches!(found, Err(RevolveError::UnsupportedSide { segment: 1, .. })),
                "{sense} {angle}: {:?}",
                found.map(|_| ())
            );
        }
    }
}

#[test]
fn cones_keep_their_measures_moved_and_inverted() {
    for case in cases() {
        let built = check(case.corners, case.cones, TAU, case.name);
        let exact = [case.volume, case.area];
        assert_moved_and_inverted(built.body(), exact, case.name);
    }
}
