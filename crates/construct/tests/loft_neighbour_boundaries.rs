//! P4-15 part b, the boundaries and the errors of
//! `end_derivatives_from_surface`: the gap under the linear tolerance (`<`
//! passes, `>=` is `SectionOffSurface`), the number of paths, a zero or
//! non-finite `across`, the order the errors come in, and the side of the
//! neighbour the partials are taken from.
//!
//! Written before the implementation; public API only; names provisional.

use crate::common;
use crate::ends_common;

use common::*;
use ends_common::*;
use geometry::{Curve2, GeometryError, Line2, Plane, Point2, Vector2};
use nurbs::NurbsCurve;
use rcad_construct::{
    ConstructError, EndDerivatives, EndSurfaceOptions, LoftEnd, end_derivatives_from_surface,
};

const ENDS: [LoftEnd; 2] = [LoftEnd::First, LoftEnd::Last];

fn linear() -> f64 {
    tolerance().linear()
}

/// The plane `z = 0` (`u = x`, `v = y`), wide enough that either side of any
/// site is inside it.
fn plane() -> Plane {
    Plane::new(
        unit_frame_at(0.0),
        range(-1.0, 3.0),
        range(-1.0, 3.0),
        tolerance(),
    )
    .unwrap()
}

/// `(t, 0)` on `[a, b]`: dyadic, so exact at the ends, the only Greville sites
/// of a line.
fn path_over(a: f64, b: f64) -> Line2 {
    Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), range(a, b)).unwrap()
}

fn path() -> Line2 {
    path_over(0.0, 1.0)
}

fn raised_line(z0: f64, z1: f64) -> NurbsCurve {
    line_curve(p(0.0, 0.0, z0), p(1.0, 0.0, z1), 0.0, 1.0)
}

fn helper_at(
    end: LoftEnd,
    section: &[NurbsCurve],
    paths: &[&dyn Curve2],
    across: Vector2,
) -> Result<EndDerivatives, ConstructError> {
    end_derivatives_from_surface(
        end,
        section,
        &plane(),
        paths,
        across,
        with_curvature(true),
        tolerance(),
    )
}

fn up() -> Vector2 {
    Vector2::new(0.0, 1.0)
}

fn is_invalid_direction(r: &Result<EndDerivatives, ConstructError>) -> bool {
    matches!(
        r,
        Err(ConstructError::Geometry(GeometryError::InvalidDirection))
    )
}

// ---- the gap ----

#[test]
fn a_section_just_under_the_tolerance_from_the_surface_passes() {
    let g = next_down(linear());
    let path = path();
    for end in ENDS {
        for (z0, z1) in [(g, g), (0.0, g), (g, 0.0), (-g, g)] {
            let got = helper_at(end, &[raised_line(z0, z1)], &[&path], up());
            assert!(got.is_ok(), "{end:?} ({z0:e}, {z1:e}): {:?}", got.err());
        }
    }
}

#[test]
fn a_section_at_or_over_the_tolerance_is_refused_with_its_gap_and_site() {
    let path = path();
    for end in ENDS {
        for g in [linear(), next_up(linear()), 2.0 * linear()] {
            for (z0, z1, site) in [(g, 0.0, 0.0), (0.0, g, 1.0)] {
                match helper_at(end, &[raised_line(z0, z1)], &[&path], up()) {
                    Err(ConstructError::SectionOffSurface {
                        segment: 0,
                        parameter,
                        gap,
                    }) => {
                        assert_eq!(parameter, site);
                        assert_eq!(gap.to_bits(), g.to_bits());
                    }
                    other => panic!("{end:?} site {site}, gap {g:e}: {other:?}"),
                }
            }
        }
    }
}

#[test]
fn the_gap_is_the_distance_below_the_surface_and_along_it() {
    let path = path();
    let g = linear();
    for end in ENDS {
        assert!(matches!(
            helper_at(end, &[raised_line(-g, 0.0)], &[&path], up()),
            Err(ConstructError::SectionOffSurface { segment: 0, .. })
        ));
        for (dx, dy) in [(g, 0.0), (0.0, g)] {
            let c = line_curve(p(dx, dy, 0.0), p(1.0 + dx, dy, 0.0), 0.0, 1.0);
            assert!(matches!(
                helper_at(end, &[c], &[&path], up()),
                Err(ConstructError::SectionOffSurface { segment: 0, .. })
            ));
        }
    }
}

#[test]
fn the_off_surface_segment_is_named() {
    let first = line_curve(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), 0.0, 1.0);
    let second = line_curve(p(1.0, 0.0, 0.0), p(2.0, 0.0, 2.0 * linear()), 1.0, 2.0);
    let (a, b) = (path(), path_over(1.0, 2.0));
    match helper_at(LoftEnd::Last, &[first, second], &[&a, &b], up()) {
        Err(ConstructError::SectionOffSurface {
            segment: 1,
            parameter,
            ..
        }) => assert_eq!(parameter, 2.0),
        other => panic!("{other:?}"),
    }
}

// ---- the order of the errors ----

#[test]
fn an_empty_section_is_no_segments_before_anything_else() {
    let a = path();
    assert!(matches!(
        helper_at(LoftEnd::First, &[], &[], up()),
        Err(ConstructError::NoSegments)
    ));
    assert!(matches!(
        helper_at(LoftEnd::Last, &[], &[&a], Vector2::new(0.0, 0.0)),
        Err(ConstructError::NoSegments)
    ));
}

#[test]
fn the_number_of_paths_must_equal_the_number_of_segments() {
    let a = path();
    let section = [raised_line(0.0, 0.0), raised_line(0.0, 0.0)];
    for end in ENDS {
        for (paths, found) in [
            (vec![&a as &dyn Curve2], 1),
            (vec![], 0),
            (vec![&a as &dyn Curve2, &a, &a], 3),
        ] {
            match helper_at(end, &section, &paths, up()) {
                Err(ConstructError::PathCountMismatch {
                    expected: 2,
                    found: f,
                }) => {
                    assert_eq!(f, found)
                }
                other => panic!("{found} paths: {other:?}"),
            }
        }
        let two = [&a as &dyn Curve2, &a];
        assert!(helper_at(end, &section, &two, up()).is_ok());
    }
}

#[test]
fn the_path_count_comes_before_across_and_before_the_section_is_measured() {
    let a = path();
    assert!(matches!(
        helper_at(LoftEnd::First, &[raised_line(5.0, 5.0)], &[&a, &a], up()),
        Err(ConstructError::PathCountMismatch {
            expected: 1,
            found: 2
        })
    ));
    assert!(matches!(
        helper_at(
            LoftEnd::First,
            &[raised_line(0.0, 0.0)],
            &[&a, &a],
            Vector2::new(0.0, 0.0)
        ),
        Err(ConstructError::PathCountMismatch { .. })
    ));
    assert!(is_invalid_direction(&helper_at(
        LoftEnd::Last,
        &[raised_line(5.0, 5.0)],
        &[&a],
        Vector2::new(0.0, 0.0)
    )));
}

#[test]
fn an_across_that_is_zero_or_not_finite_is_invalid_direction() {
    let a = path();
    for end in ENDS {
        for across in [
            Vector2::new(0.0, 0.0),
            Vector2::new(-0.0, 0.0),
            Vector2::new(0.0, -0.0),
            Vector2::new(f64::NAN, 1.0),
            Vector2::new(1.0, f64::NAN),
            Vector2::new(0.0, f64::INFINITY),
            Vector2::new(f64::NEG_INFINITY, 0.0),
        ] {
            let got = helper_at(end, &[raised_line(0.0, 0.0)], &[&a], across);
            assert!(is_invalid_direction(&got), "{end:?} {across:?}: {got:?}");
        }
    }
}

#[test]
fn the_smallest_subnormal_in_one_component_is_not_refused() {
    let a = path();
    let tiny = f64::from_bits(1);
    for end in ENDS {
        for across in [
            Vector2::new(0.0, tiny),
            Vector2::new(tiny, 0.0),
            Vector2::new(-tiny, 0.0),
            Vector2::new(0.0, -tiny),
        ] {
            let got = helper_at(end, &[raised_line(0.0, 0.0)], &[&a], across);
            assert!(got.is_ok(), "{end:?} {across:?}: {:?}", got.err());
        }
    }
}

#[test]
fn the_first_segment_with_an_error_is_reported() {
    let off = line_curve(p(0.0, 0.0, 1.0), p(1.0, 0.0, 1.0), 0.0, 1.0);
    let on = line_curve(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), 0.0, 1.0);
    let second = line_curve(p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0), 1.0, 2.0);
    let a = path();
    let short = path_over(1.0, 1.5);
    assert!(matches!(
        helper_at(LoftEnd::First, &[off, second.clone()], &[&a, &short], up()),
        Err(ConstructError::SectionOffSurface { segment: 0, .. })
    ));
    assert!(matches!(
        helper_at(
            LoftEnd::First,
            &[on.clone(), second.clone()],
            &[&a, &short],
            up()
        ),
        Err(ConstructError::Geometry(_))
    ));
    let b = path_over(1.0, 2.0);
    assert!(helper_at(LoftEnd::First, &[on, second], &[&a, &b], up()).is_ok());
}

#[test]
fn a_path_that_leaves_the_neighbour_is_a_geometry_error() {
    let wide = Line2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(5.0, 0.0),
        range(0.0, 1.0),
    )
    .unwrap();
    let c = line_curve(p(0.0, 0.0, 0.0), p(5.0, 0.0, 0.0), 0.0, 1.0);
    for end in ENDS {
        assert!(matches!(
            helper_at(end, std::slice::from_ref(&c), &[&wide], up()),
            Err(ConstructError::Geometry(
                GeometryError::ParameterOutOfDomain { .. }
            ))
        ));
    }
}

// ---- the sides ----

/// The sphere piece with `v` in `domain`, the section at latitude `phi0`, and
/// the helper's result for `across` at `end`.
fn on_sphere(
    end: LoftEnd,
    domain: (f64, f64),
    phi0: f64,
    across: Vector2,
) -> Result<EndDerivatives, ConstructError> {
    let eq = equator();
    let dom = eq.domain();
    let path = Line2::new(Point2::new(dom.start(), phi0), Vector2::new(1.0, 0.0), dom).unwrap();
    let sphere = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, range(domain.0, domain.1));
    end_derivatives_from_surface(
        end,
        &[at_latitude(&eq, phi0)],
        &sphere,
        &[&path as &dyn Curve2],
        across,
        with_curvature(true),
        tolerance(),
    )
}

fn is_side_out(r: &Result<EndDerivatives, ConstructError>) -> bool {
    matches!(
        r,
        Err(ConstructError::Geometry(
            GeometryError::SideOutOfDomain { .. }
        ))
    )
}

/// The neighbour lies where `-across` points at `First` and where `across`
/// points at `Last`; the partials come from that side, so at the neighbour's
/// domain end only the side inside it is accepted.
#[test]
fn the_side_in_v_is_the_neighbours_and_the_wrong_side_is_out_of_domain() {
    // First, loft going up: the neighbour is below, its domain ends at the section.
    assert!(on_sphere(LoftEnd::First, (-1.0, 0.3), 0.3, Vector2::new(0.0, 0.5)).is_ok());
    assert!(is_side_out(&on_sphere(
        LoftEnd::First,
        (-1.0, 0.3),
        0.3,
        Vector2::new(0.0, -0.5)
    )));
    // Last, loft going up: the neighbour is above, its domain starts at the section.
    assert!(on_sphere(LoftEnd::Last, (0.3, 1.0), 0.3, Vector2::new(0.0, 0.5)).is_ok());
    assert!(is_side_out(&on_sphere(
        LoftEnd::Last,
        (0.3, 1.0),
        0.3,
        Vector2::new(0.0, -0.5)
    )));
}

#[test]
fn a_zero_component_takes_the_plain_side_and_the_end_of_its_domain_takes_before() {
    // The plane's `v` domain ends at the section, `y = 0`: with `across.v == 0`
    // the side in `v` is the plain one, `Before` at the domain's end (`After`
    // would leave the domain). The side in `u` follows `across.u`.
    let plane = Plane::new(
        unit_frame_at(0.0),
        range(-1.0, 3.0),
        range(-1.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let a = path();
    for end in ENDS {
        for across in [Vector2::new(0.5, 0.0), Vector2::new(-0.5, 0.0)] {
            let got = end_derivatives_from_surface(
                end,
                &[raised_line(0.0, 0.0)],
                &plane,
                &[&a],
                across,
                with_curvature(true),
                tolerance(),
            );
            assert!(got.is_ok(), "{end:?} {across:?}: {:?}", got.err());
        }
    }
}

fn with_curvature(curvature: bool) -> EndSurfaceOptions {
    EndSurfaceOptions::default().with_curvature(curvature)
}

#[test]
fn the_options_default_asks_for_the_tangent_only() {
    let a = path();
    let got = end_derivatives_from_surface(
        LoftEnd::First,
        &[raised_line(0.0, 0.0)],
        &plane(),
        &[&a],
        up(),
        EndSurfaceOptions::default(),
        tolerance(),
    )
    .unwrap();
    assert!(got.second.is_none());
    assert!(!EndSurfaceOptions::default().curvature);
    assert!(EndSurfaceOptions::default().with_curvature(true).curvature);
}
