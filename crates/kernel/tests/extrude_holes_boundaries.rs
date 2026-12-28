//! What an extrusion refuses in a profile with holes, and each limit at, just
//! under and just over.

use crate::extrude::{arch as outline_arch, at, edges_in_turn, line, parabola, polygon, up};
use crate::extrude_holes::{arch, plate, round, triangle, with_holes};
use construct::{ConstructError, Profile, ProfileCurve, ProfileEdge};
use geometry::{GeometryError, Line, Point3, Vector3};
use numeric::Tolerance;
use nurbs::MAX_KNOT;
use rcad_kernel::{
    ExtrudeError, Inventory, LayeredBody, LayeredError, extrude_sheet, extrude_solid,
};
use topology::{Body, GeometricError, IdSource, MisfitKind, StableId, TopologyError};

type Extrude = fn(&Profile, Vector3, Tolerance, IdSource) -> Result<LayeredBody, ExtrudeError>;

/// Built as a solid and as a sheet, which refuse the same input. Whatever is built
/// passes `validate_geometry`, which the extrusion runs itself, and `validate`, and
/// has a complete report.
fn extrude(
    profile: &Profile,
    vector: Vector3,
    tolerance: Tolerance,
) -> Result<LayeredBody, ExtrudeError> {
    let solid = extrude_solid(profile, vector, tolerance, IdSource::new());
    let sheet = extrude_sheet(profile, vector, tolerance, IdSource::new());
    match (&solid, &sheet) {
        (Ok(solid), Ok(sheet)) => {
            for built in [solid, sheet] {
                let (body, count) = (built.body(), edges_in_turn(profile).len());
                let inventory = Inventory::of(body);
                built.report().check(&[], &inventory, count).unwrap();
                body.validate(tolerance).unwrap();
            }
        }
        (Err(solid), Err(sheet)) => assert_eq!(solid, sheet),
        _ => panic!("{solid:?} {sheet:?}"),
    }
    solid
}

fn refused(profile: &Profile, vector: Vector3) -> ExtrudeError {
    extrude(profile, vector, Tolerance::default()).unwrap_err()
}

/// One hole, and two of different kinds.
fn profiles() -> [Profile; 2] {
    let (one, two) = (round(-3.0, 0.0, 2.0).curves, triangle(1.0, 1.0).curves);
    [vec![one.clone()], vec![one, two]].map(|holes| with_holes(plate().curves, holes))
}

/// The height between the caps, `<` the linear tolerance, is refused.
#[test]
fn a_tunnel_as_long_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for profile in profiles() {
        for sign in [1.0, -1.0] {
            let under = limit.next_down();
            let too_low = GeometryError::ExtentBelowTolerance { extent: under };
            assert_eq!(
                refused(&profile, up(sign * under)),
                ExtrudeError::Construct(too_low.into())
            );
            for height in [limit, limit.next_up()] {
                let built = extrude(&profile, up(sign * height), Tolerance::default());
                assert!(built.is_ok(), "{height} {built:?}");
            }
        }
    }
}

#[test]
fn a_bad_vector_is_refused_with_holes_too() {
    for profile in profiles() {
        for [x, y] in [[1.0, 0.0], [0.0, -2.0], [3.0, 4.0]] {
            assert_eq!(
                refused(&profile, Vector3::new(x, y, 0.0)),
                ExtrudeError::Construct(ConstructError::DirectionInProfilePlane)
            );
        }
        assert_eq!(
            refused(&profile, Vector3::ZERO),
            ExtrudeError::Construct(GeometryError::InvalidDirection.into())
        );
    }
}

/// The position in the report of the one spline of `profile`, which is in its hole.
fn spline_of_the_hole(profile: &Profile) -> usize {
    let edges = edges_in_turn(profile);
    let mut splines = edges
        .iter()
        .enumerate()
        .filter(|(_, (edge, _))| matches!(edge, ProfileEdge::Spline { .. }));
    let (spline, _) = splines.next().unwrap();
    assert!(splines.next().is_none() && spline >= profile.outer().edges().len());
    spline
}

/// Whether the hole's spline sweeps a wall that is refused as flat. Anything else
/// has to be a valid body.
fn is_flat(outer: Vec<ProfileCurve>, hole: Vec<ProfileCurve>, vector: Vector3) -> bool {
    let profile = with_holes(outer, vec![hole]);
    let spline = spline_of_the_hole(&profile);
    match extrude(&profile, vector, Tolerance::default()) {
        Ok(_) => false,
        Err(ExtrudeError::Side {
            segment,
            error: ConstructError::DirectionInProfilePlane,
            ..
        }) if segment == spline => true,
        Err(error) => panic!("{error:?}"),
    }
}

/// Seen along the push, the parabola's middle pole is `width` from the line
/// through the other two. `<` the linear tolerance is refused, as it is for the
/// outer loop in `extrude_boundaries.rs`. Here and in the next two tests every
/// number that is compared is exact.
#[test]
fn a_bent_wall_seen_as_a_line_at_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for (width, flat) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        // In the hole's plane, which is close to the push.
        let corner = |x: f64, down: f64| Point3::new(x, width * down, -6.0 * down);
        let outer = [[-2.0, -1.0], [6.0, -1.0], [6.0, 2.0], [-2.0, 2.0]];
        let outer = polygon(&outer.map(|[x, down]| corner(x, down)));
        let (start, end) = (corner(0.0, 0.0), corner(4.0, 0.0));
        let hole = vec![line(start, end), parabola([end, corner(2.0, 1.0), start])];
        for push in [up(1000.0), up(-1000.0)] {
            let found = is_flat(outer.clone(), hole.clone(), push);
            assert_eq!(found, flat, "{width} {push:?}");
        }
    }
}

/// A straight spline pushed almost along itself: seen along the push, its far
/// end is `reach` from its start. `<` the linear tolerance is refused, and from
/// there on it is a strip.
#[test]
fn a_straight_wall_pushed_along_itself_at_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for (reach, flat) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        let corner = |x: f64, y: f64| Point3::new(x * reach, y, x * 4.0);
        let outer = [[-1.0, 1.0], [-1.0, -4.0], [2.0, -4.0], [2.0, 1.0]];
        let outer = polygon(&outer.map(|[x, y]| corner(x, y)));
        let [a, b] = [corner(0.0, 0.0), corner(1.0, 0.0)];
        let [c, d] = [corner(1.0, -3.0), corner(0.0, -3.0)];
        let straight = parabola([a, corner(0.5, 0.0), b]);
        let hole = vec![straight, line(b, c), line(c, d), line(d, a)];
        for push in [up(1000.0), up(-1000.0)] {
            let found = is_flat(outer.clone(), hole.clone(), push);
            assert_eq!(found, flat, "{reach} {push:?}");
        }
    }
}

/// Both are seen as a line, by a push at 45 degrees to the plane. A spline whose
/// middle pole is `<` the linear tolerance from the line through its ends is
/// straight and sweeps a strip. From there on it is bent and refused.
#[test]
fn a_wall_as_bent_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for (bend, flat) in [
        (limit.next_down(), false),
        (limit, true),
        (limit.next_up(), true),
    ] {
        let corners = [at(4.0, 0.0), at(4.0, 3.0), at(0.0, 3.0), at(0.0, 0.0)];
        let mut hole = polygon(&corners);
        hole[3] = parabola([at(0.0, 0.0), at(2.0, -bend), at(4.0, 0.0)]);
        for rise in [1.0, -1.0] {
            let push = Vector3::new(0.0, 1.0, rise);
            let found = is_flat(plate().curves, hole.clone(), push);
            assert_eq!(found, flat, "{bend} {push:?}");
        }
    }
}

/// The error counts the edges of a hole on after those of the loops before it, as
/// the report does.
#[test]
fn the_error_names_the_edge_of_a_hole() {
    // A spline's parameter stops at `MAX_KNOT`, and so does its length.
    let holes = vec![triangle(-4.0, 0.0).curves, arch(1.0, 0.0).curves];
    let profile = with_holes(plate().curves, holes);
    let spline = spline_of_the_hole(&profile);
    assert!([7, 8].contains(&spline));
    assert!(extrude(&profile, up(MAX_KNOT), Tolerance::default()).is_ok());
    for over in [up(MAX_KNOT.next_up()), up(-MAX_KNOT.next_up())] {
        let error = refused(&profile, over);
        assert!(
            matches!(
                error,
                ExtrudeError::Side {
                    segment,
                    error: ConstructError::Nurbs(_),
                    ..
                } if segment == spline
            ),
            "{error:?}"
        );
        assert!(error.to_string().starts_with(&format!("side {spline}: ")));
    }
}

/// With a bad edge in the outer loop and one in the hole, the outer one is named.
#[test]
fn the_outer_loop_is_swept_first() {
    let hole = polygon(&[at(1.5, 0.5), at(2.5, 0.5), at(2.0, 1.5)]);
    let mut bent = hole.clone();
    bent[0] = parabola([at(1.5, 0.5), at(2.0, 0.25), at(2.5, 0.5)]);
    for hole in [hole, bent] {
        let profile = with_holes(outline_arch().curves, vec![hole]);
        let error = refused(&profile, up(2.0 * MAX_KNOT));
        assert!(matches!(error, ExtrudeError::Side { segment: 1, .. }));
    }
}

/// The curves of a hole can meet within the tolerance only, and a finer one than
/// the profile was made with refuses it.
#[test]
fn a_gap_in_a_hole() {
    let gap = 9e-6;
    let mut hole = polygon(&[at(0.0, 0.0), at(2.0, 0.0), at(2.0, 2.0), at(0.0, 2.0)]);
    let short = Line::between(at(0.0, 2.0), at(0.0, gap), Tolerance::default());
    hole[3] = ProfileCurve::Line(short.unwrap());
    let profile = with_holes(plate().curves, vec![hole]);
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

/// The caps are as large as the outer loop and wider by twice the linear tolerance.
/// A hole that is past them is refused, though not one that is on them and still
/// outside the loop. A sheet has no caps.
#[test]
fn a_hole_off_the_caps() {
    let widened = 6.0 + 2.0 * Tolerance::default().linear();
    let hole = |right: f64| {
        let corners = [at(4.0, -1.0), at(4.0, 1.0), at(right, 0.0)];
        with_holes(plate().curves, vec![polygon(&corners)])
    };
    for vector in [up(5.0), Vector3::new(1.0, -2.0, -2.5)] {
        for (right, fits) in [(6.0, true), (widened - 1e-9, true), (widened + 1e-9, false)] {
            let extrude = |extrude: Extrude| {
                extrude(&hole(right), vector, Tolerance::default(), IdSource::new())
            };
            assert!(extrude(extrude_sheet).is_ok());
            match extrude(extrude_solid) {
                Ok(_) => assert!(fits, "{right}"),
                Err(ExtrudeError::Invalid { .. }) => assert!(!fits, "{right}"),
                Err(error) => panic!("{right} {error:?}"),
            }
        }
    }
}

/// A source with `left` IDs to give out: loading a record skips past its last.
pub fn source_with(left: u64) -> IdSource {
    let mut record = Body::new(IdSource::new()).record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    Body::from_record(&record, source.clone(), Tolerance::default()).unwrap();
    source
}

/// Wherever the source runs out, in the outline, in a tunnel or in the new shells
/// of a sheet, the error is the same.
#[test]
fn a_source_that_runs_out_of_ids() {
    let out = ExtrudeError::Layered(LayeredError::Topology(TopologyError::IdsExhausted));
    for profile in profiles() {
        for extrude in [extrude_solid, extrude_sheet] {
            let extrude = |ids| extrude(&profile, up(5.0), Tolerance::default(), ids);
            let fresh = IdSource::new();
            extrude(fresh.clone()).unwrap();
            let needed = fresh.last().unwrap().get();
            assert!(extrude(source_with(needed)).is_ok());
            for left in 0..needed {
                assert_eq!(extrude(source_with(left)).unwrap_err(), out, "{left}");
            }
        }
    }
}
