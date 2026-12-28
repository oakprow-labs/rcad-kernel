//! What a full turn with poles refuses, and each limit at, just under and just over.

use crate::extrude::{at, counts, edge_id, get, line, placed, profile};
use crate::extrude_holes_boundaries::source_with;
use crate::revolve::upright;
use crate::revolve_boundaries::{assert_short, assert_touches, construct_error, refused, revolve};
use crate::revolve_on_axis::named;
use crate::revolve_poles::{assert_flux, bead, bezier, dome, outlines, sphere, spire};
use crate::revolve_rims::{assert_rims, cylinder_radii, rims};
use crate::revolve_ring::{assert_volume_and_error, integral_along};
use construct::{ConstructError, Profile, ProfileCurve};
use geometry::{Line, Point3, RigidTransform};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_kernel::{Kind, LayeredBody, LayeredError, LayeredRole, RevolveError, revolve_solid};
use std::f64::consts::{PI, TAU};
use test_bodies::placements::Placements;
use topology::{GeometricError, IdSource, MisfitKind, TopologyError};

const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };

fn limit() -> f64 {
    Tolerance::default().linear()
}

/// Distances under the linear tolerance, and past the axis by less than that.
fn near_the_axis() -> [f64; 4] {
    [0.0, limit() / 2.0, limit().next_down(), -0.9 * limit()]
}

fn built(profile: &Profile) -> LayeredBody {
    let built = revolve(profile, TAU, Tolerance::default()).unwrap();
    let check = built.body().validate_geometry(Tolerance::default());
    check.unwrap();
    built
}

/// The control points of the seam of side `i`, a spline.
fn seam(built: &LayeredBody, i: usize) -> Vec<Point3> {
    let edge = edge_id(built, LayeredRole::RingEdge { ring: 0 }, i);
    let curve = get(built.body().edges(), edge).curve().as_any();
    let curve: &NurbsCurve = curve.downcast_ref().unwrap();
    curve.control_points().to_vec()
}

/// The volume of a turn about the y axis: by Green's theorem the integral of `x^2 / 2`
/// over `y`, times the angle.
fn assert_swept(built: &LayeredBody, profile: &Profile, what: &str) {
    let moment = integral_along(profile, 100, |p, along| p.x * p.x / 2.0 * along.y);
    assert_volume_and_error(built.body(), TAU * moment, what);
}

/// A round side from one distance from the axis to another, closed by a line.
fn round_side(start: f64, end: f64) -> Profile {
    profile(vec![
        bezier(&[[start, -1.0], [2.0, -1.0], [2.0, 1.0], [end, 1.0]]),
        line(at(end, 1.0), at(start, -1.0)),
    ])
}

/// Ends `<` the linear tolerance from the axis are poles, on the axis itself. At the
/// tolerance the edge between them is a thin wall, which makes a ring.
#[test]
fn a_profile_end_as_far_from_the_axis_as_the_linear_tolerance() {
    for near in near_the_axis() {
        let ball = built(&round_side(near, near));
        assert_eq!(counts(ball.body()), [2, 1, 1, 1, 1], "{near}");
        for (_, vertex) in ball.body().vertices().iter() {
            let p = vertex.position();
            assert_eq!((p.x, p.z), (0.0, 0.0));
        }
        let points = seam(&ball, 0);
        assert_eq!([points[0].x, points[3].x], [0.0; 2]);
        assert_eq!([points[1].x, points[2].x], [2.0; 2]);
    }
    for near in [limit(), limit().next_up()] {
        // Built since P4-26a: a ring of the spline side and a cylinder that thin.
        let ring = built(&round_side(near, near));
        assert_eq!(counts(ring.body()), [2, 4, 2, 2, 1], "{near}");
        assert_eq!(cylinder_radii(ring.body()), [near]);
        assert_rims(ring.body(), TAU, 2, 2.0, "thin wall");
    }
    for past in [-limit(), -limit() * (1.0 + 1e-9)] {
        let crosses = construct_error(ConstructError::ProfileCrossesAxis);
        assert_eq!(refused(&round_side(past, past), TAU), crosses);
    }
}

/// An edge with one end on the axis is not on it, so the pole has no edge along the
/// axis beside it.
#[test]
fn one_profile_end_as_far_from_the_axis_as_the_linear_tolerance() {
    for off in [limit(), 1.5 * limit()] {
        for on in near_the_axis() {
            assert_touches(&refused(&round_side(on, off), TAU), 0);
            assert_touches(&refused(&round_side(off, on), TAU), 1);
        }
    }
}

/// The same on a tilted axis, where rounding decides at the tolerance itself.
#[test]
fn a_profile_end_near_a_tilted_axis() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let mut places = Placements::new(26, 10.0, fine).unwrap();
    for _ in 0..50 {
        let to = RigidTransform::new(places.general());
        let axis = upright().moved(&to);
        let ball = |near: f64| {
            let poles = [[near, -1.0], [2.0, -1.0], [2.0, 1.0], [near, 1.0]];
            let curves = [bezier(&poles), line(at(near, 1.0), at(near, -1.0))];
            profile(curves.iter().map(|curve| placed(curve, &to)).collect())
        };
        let turned = |profile: &Profile| {
            let (tolerance, ids) = (Tolerance::default(), IdSource::new());
            revolve_solid(profile, axis.origin, axis.direction, TAU, tolerance, ids)
        };
        for share in [0.0, 0.5, 1.0 - 1e-6, -0.99] {
            let ball = turned(&ball(share * limit())).unwrap();
            assert_eq!(counts(ball.body()), [2, 1, 1, 1, 1], "{share}");
        }
        let over = ball(limit() * (1.0 + 1e-6));
        // The profile turns some of them round.
        let mut sources = over.outer().sources().iter();
        let side = sources.position(|&source| source == 0);
        // Built since P4-26a: a ring of the spline side and a cylinder that thin.
        let ring = turned(&over).unwrap();
        let checked = ring.body().validate_geometry(Tolerance::default());
        checked.unwrap();
        assert_eq!(counts(ring.body()), [2, 4, 2, 2, 1]);
        let [radius] = cylinder_radii(ring.body())[..] else {
            panic!("one cylinder")
        };
        assert!((radius - limit() * (1.0 + 1e-6)).abs() < 1e-12, "{radius}");
        assert_eq!(rims(ring.body()).len(), 2);
        assert!(named(&ring, Kind::Face, SIDE, side).is_some());
    }
}

/// From pole to pole with a waist between, whose control points are `near` the axis.
/// The curve reaches them.
fn waisted(near: f64) -> Profile {
    let poles = [
        [0.0, -3.0],
        [3.0, -3.0],
        [near, -1.0],
        [near, 0.0],
        [near, 1.0],
        [3.0, 3.0],
        [0.0, 3.0],
    ];
    let points = poles.map(|[x, y]| at(x, y)).to_vec();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0];
    let knots = KnotVector::new(2, knots).unwrap();
    let curve = NurbsCurve::new(knots, points, vec![1.0; 7]).unwrap();
    profile(vec![
        ProfileCurve::Spline(curve),
        line(at(0.0, 3.0), at(0.0, -3.0)),
    ])
}

/// A side that comes back to the axis between its ends would make the solid meet
/// itself there, or nearly. At the tolerance it has a neck that thick.
#[test]
fn a_side_that_touches_the_axis_at_its_middle() {
    for near in near_the_axis() {
        assert_short(&refused(&waisted(near), TAU), 0, near.abs());
    }
    for near in [limit(), limit().next_up(), 1.0] {
        let profile = waisted(near);
        let neck = built(&profile);
        assert_eq!(counts(neck.body()), [2, 1, 1, 1, 1]);
        assert_swept(&neck, &profile, "waist");
    }
    let crosses = construct_error(ConstructError::ProfileCrossesAxis);
    assert_eq!(refused(&waisted(-limit()), TAU), crosses);
}

/// The spire's tip with its second control point `near` the axis.
fn tip(near: f64) -> Profile {
    let mut curves = spire().curves;
    curves[1] = bezier(&[[3.0, 0.0], [near, 1.0], [0.0, 3.0]]);
    profile(curves)
}

/// Control points next to a pole that are `<` the linear tolerance from the axis go on
/// to it with the pole: the side ends along the axis. From the tolerance on they stay.
#[test]
fn a_side_that_ends_along_the_axis() {
    for near in near_the_axis() {
        let tip = built(&tip(near));
        assert_eq!(counts(tip.body()), [2, 2, 2, 2, 1]);
        let points = seam(&tip, 1).iter().map(|p| p.x).collect::<Vec<_>>();
        assert_eq!(points, [3.0, 0.0, 0.0], "{near}");
        assert_volume_and_error(tip.body(), TAU * spire().moment, "tip");
    }
    for near in [limit(), limit().next_up()] {
        let profile = tip(near);
        let tip = built(&profile);
        assert_eq!(seam(&tip, 1)[1].x, near);
        assert_swept(&tip, &profile, "tip");
    }
    let crosses = construct_error(ConstructError::ProfileCrossesAxis);
    assert_eq!(refused(&tip(-limit()), TAU), crosses);
}

/// A quadratic whose last three control points are `<` the linear tolerance from the
/// axis is on it for all of its last piece. That is not a pole, and is refused.
#[test]
fn a_side_that_runs_along_the_axis_before_its_end() {
    let side = |near: f64| {
        let points = [[3.0, 0.0], [near, 1.0], [0.0, 2.0], [0.0, 3.0]];
        let points = points.map(|[x, y]| at(x, y)).to_vec();
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let curve = NurbsCurve::new(knots, points, vec![1.0; 4]).unwrap();
        let mut curves = spire().curves;
        curves[1] = ProfileCurve::Spline(curve);
        profile(curves)
    };
    for near in near_the_axis() {
        assert_short(&refused(&side(near), TAU), 1, near.abs());
    }
    for near in [limit(), limit().next_up()] {
        let tip = built(&side(near));
        assert_eq!(counts(tip.body()), [2, 2, 2, 2, 1]);
        assert_swept(&tip, &side(near), "tip");
    }
}

/// At a pole the end and the control points next to it go on to the axis, together at
/// most as many as the degree, so at most one fewer than the degree next to the end.
/// With one more a whole piece of the side would be there.
#[test]
fn as_many_control_points_on_the_axis_as_the_degree() {
    // From the rim up or down to the pole, with control points at distances `near`
    // between, the last of them next to the pole.
    let side = |degree: usize, near: &[f64], way: f64| {
        let step = way * 3.0 / (near.len() + 1) as f64;
        let mut points = vec![at(3.0, 0.0)];
        for &x in near {
            points.push(at(x, step * points.len() as f64));
        }
        points.push(at(0.0, way * 3.0));
        let last = points.len() - degree;
        let mut knots = vec![0.0; degree];
        knots.extend((0..=last).map(|k| k as f64));
        knots.extend(vec![last as f64; degree]);
        let (knots, weights) = (KnotVector::new(degree, knots), vec![1.0; points.len()]);
        let curve = NurbsCurve::new(knots.unwrap(), points, weights).unwrap();
        let mut curves = spire().curves;
        curves[1] = ProfileCurve::Spline(curve);
        curves[2] = line(at(0.0, way * 3.0), at(0.0, 0.0));
        // Of degree 1 it has corners, where the profile is not to cut it.
        let profile = Profile::new(curves, vec![], PI, Tolerance::default()).unwrap();
        let position = profile.outer().sources().iter().position(|&s| s == 1);
        (profile, position.unwrap())
    };
    let on_axis = |built: &LayeredBody, i: usize| {
        let points = seam(built, i);
        points.iter().filter(|p| (p.x, p.z) == (0.0, 0.0)).count()
    };
    for (degree, way) in (1..=4).flat_map(|degree| [(degree, 1.0), (degree, -1.0)]) {
        for near in near_the_axis() {
            let (profile, i) = side(degree, &vec![near; degree - 1], way);
            let tip = built(&profile);
            assert_eq!(counts(tip.body()), [2, 2, 2, 2, 1]);
            assert_eq!(on_axis(&tip, i), degree, "{near}");
            let (profile, i) = side(degree, &vec![near; degree], way);
            assert_short(&refused(&profile, TAU), i, near.abs());
        }
        for off in [limit(), limit().next_up()] {
            let mut near = vec![0.5 * limit(); degree];
            near[0] = off;
            let (profile, i) = side(degree, &near, way);
            assert_eq!(on_axis(&built(&profile), i), degree, "{off}");
        }
    }
}

/// The control points are what is measured, so one near the axis that is not next to
/// the pole is refused, though the curve does not reach it.
#[test]
fn a_control_point_near_the_axis_apart_from_the_pole() {
    let side = |near: f64| {
        let mut curves = spire().curves;
        curves[1] = bezier(&[[3.0, 0.0], [near, 1.0], [2.0, 2.0], [0.0, 3.0]]);
        profile(curves)
    };
    for near in near_the_axis() {
        assert_short(&refused(&side(near), TAU), 1, near.abs());
    }
    for near in [limit(), limit().next_up()] {
        assert_swept(&built(&side(near)), &side(near), "bent");
    }
}

/// Refused until P4-26a, whichever side of the spline the wall is on. With a flat ring
/// between them the circles are still splines.
#[test]
fn a_spline_beside_a_cylinder_is_refused() {
    let base = line(at(0.0, 0.0), at(3.0, 0.0));
    let wall = |top: f64| line(at(3.0, 0.0), at(3.0, top));
    let bullet = vec![
        base.clone(),
        wall(2.0),
        bezier(&[[3.0, 2.0], [3.0, 4.0], [0.0, 4.0]]),
        line(at(0.0, 4.0), at(0.0, 0.0)),
    ];
    // Built since P4-26a: as much volume as the cylinder and the dome.
    let bullet = profile(bullet);
    let dome = built(&bullet);
    assert_eq!(counts(dome.body()), [3, 4, 3, 3, 1]);
    assert_rims(dome.body(), TAU, 1, 3.0, "bullet");
    assert_flux(dome.body(), TAU * 15.6, "bullet");
    let turned_over = vec![
        bezier(&[[0.0, -2.0], [3.0, -2.0], [3.0, 0.0]]),
        wall(2.0),
        line(at(3.0, 2.0), at(0.0, 2.0)),
        line(at(0.0, 2.0), at(0.0, -2.0)),
    ];
    let turned_over = profile(turned_over);
    let cup = built(&turned_over);
    assert_eq!(counts(cup.body()), [3, 4, 3, 3, 1]);
    assert_rims(cup.body(), TAU, 1, 3.0, "turned over");
    assert_flux(cup.body(), TAU * 15.6, "turned over");
    let shouldered = profile(vec![
        base,
        wall(2.0),
        line(at(3.0, 2.0), at(2.0, 2.0)),
        bezier(&[[2.0, 2.0], [2.0, 4.0], [0.0, 4.0]]),
        line(at(0.0, 4.0), at(0.0, 0.0)),
    ]);
    let built = built(&shouldered);
    assert_eq!(counts(built.body()), [4, 5, 4, 5, 1]);
    assert_swept(&built, &shouldered, "shouldered");
}

/// The edge that is left of one on the axis has to be the linear tolerance long (`<`).
/// That is judged after the sides, for a spline there as for a line, also if a finer
/// tolerance let the profile have an edge that is itself too short.
#[test]
fn a_short_edge_on_the_axis_beside_the_sides_of_splines() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let edges = |near: f64, rim: f64, length: f64| {
        let middle = [near / 2.0, length / 2.0];
        let short = Line::between(at(0.0, length), at(near, 0.0), fine).unwrap();
        let last = [
            ProfileCurve::Line(short),
            bezier(&[[0.0, length], middle, [near, 0.0]]),
        ];
        last.map(|last| {
            let mut curves = vec![line(at(near, 0.0), at(3.0, 0.0))];
            if rim > 0.0 {
                curves.push(line(at(3.0, 0.0), at(3.0, rim)));
            }
            curves.push(bezier(&[[3.0, rim], [3.0, 4.0], [0.0, 4.0]]));
            curves.push(line(at(0.0, 4.0), at(0.0, length)));
            curves.push(last);
            Profile::new(curves, vec![], fine.angular(), fine).unwrap()
        })
    };
    let under = limit().next_down();
    for near in [0.0, 0.9 * limit()] {
        for profile in edges(near, 0.0, under) {
            assert_short(&refused(&profile, TAU), 3, under);
        }
        for length in [limit(), limit().next_up()] {
            for profile in edges(near, 0.0, length) {
                assert_eq!(counts(built(&profile).body()), [2, 2, 2, 2, 1]);
            }
        }
        for profile in edges(near, 2.0, under) {
            // The sides are built since P4-26a, so the short edge is what is wrong.
            assert_short(&refused(&profile, TAU), 4, under);
        }
    }
}

/// Where two sides meet on the axis with no edge along it between them, the solid
/// would meet itself.
#[test]
fn sides_that_meet_on_the_axis_have_no_full_turn() {
    let two_beads = vec![
        bezier(&[[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]]),
        bezier(&[[0.0, 2.0], [3.0, 2.0], [3.0, 4.0], [0.0, 4.0]]),
        line(at(0.0, 4.0), at(0.0, 0.0)),
    ];
    assert_touches(&refused(&profile(two_beads), TAU), 1);
    let lens = vec![
        bezier(&[[0.0, 0.0], [2.0, -2.0], [4.0, 0.0]]),
        bezier(&[[4.0, 0.0], [2.0, 2.0], [0.0, 0.0]]),
    ];
    assert_touches(&refused(&profile(lens), TAU), 0);
}

/// A hollow ball.
#[test]
fn a_cavity_inside_a_spline_side_is_refused() {
    let hollow = vec![
        bezier(&[[0.0, -3.0], [5.0, -3.0], [5.0, 3.0], [0.0, 3.0]]),
        line(at(0.0, 3.0), at(0.0, 1.0)),
        bezier(&[[0.0, 1.0], [1.0, 1.0], [1.0, -1.0], [0.0, -1.0]]),
        line(at(0.0, -1.0), at(0.0, -3.0)),
    ];
    let error = refused(&profile(hollow), TAU);
    assert!(
        matches!(error, RevolveError::Cavity { segment: 2, .. }),
        "{error:?}"
    );
}

/// The axis edge can be near the axis and off it square to the profile's plane, which
/// the rim, at 3 mm, decides.
#[test]
fn a_pole_from_out_of_the_plane() {
    for off in [0.5 * limit(), limit().next_down(), -limit().next_down()] {
        let at = |x: f64, y: f64| Point3::new(x, y, off * (3.0 - x) / 3.0);
        let points = vec![at(3.0, 0.0), at(3.0, 2.0), at(0.0, 2.0)];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let side = NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap();
        let curves = vec![
            line(at(0.0, 0.0), at(3.0, 0.0)),
            ProfileCurve::Spline(side),
            line(at(0.0, 2.0), at(0.0, 0.0)),
        ];
        let built = built(&profile(curves));
        assert_eq!(counts(built.body()), [2, 2, 2, 2, 1]);
        let pole = built.body().vertices().iter().find(|(_, v)| {
            let p = v.position();
            (p.x, p.z) == (0.0, 0.0)
        });
        assert!(pole.is_some(), "{off}");
    }
}

/// A pole where a spline ends needs that end and the start of the edge after it both
/// `<` the linear tolerance from the axis. If one is not, neither of them is moved.
#[test]
fn a_gap_at_a_pole() {
    let across = |end: f64, start: f64| {
        let mut curves = dome().curves;
        curves[1] = bezier(&[[3.0, 0.0], [3.0, 2.0], [end, 2.0]]);
        curves[2] = line(at(start, 2.0), at(0.0, 0.0));
        curves
    };
    let near = 0.5 * limit();
    for on in [0.0, limit().next_down()] {
        for (end, start) in [(on, near), (near, on)] {
            let dome = built(&profile(across(end, start)));
            assert_eq!(counts(dome.body()), [2, 2, 2, 2, 1], "{end} {start}");
            assert_eq!(seam(&dome, 1)[2].x, 0.0);
        }
    }
    for off in [limit(), limit().next_up(), 1.4 * limit()] {
        for (end, start) in [(off, near), (near, off)] {
            assert_touches(&refused(&profile(across(end, start)), TAU), 0);
        }
    }

    let loose = Tolerance::new(1e-2, 1e-11).unwrap();
    for (end, start) in [(5e-3, 0.0), (0.0, 5e-3)] {
        let curves = across(end, start);
        let profile = Profile::new(curves, vec![], loose.angular(), loose).unwrap();
        assert!(revolve(&profile, TAU, loose).is_ok());
        assert_touches(&refused(&profile, TAU), 0);
    }
}

/// A finer tolerance than the profile was made with refuses the gap in its rim.
#[test]
fn a_gap_in_a_profile_with_a_pole() {
    let gap = 9e-6;
    let mut curves = dome().curves;
    curves[0] = line(at(0.0, 0.0), at(3.0 - gap, 0.0));
    let profile = profile(curves);
    let turned = |linear| revolve(&profile, TAU, Tolerance::new(linear, 1e-11).unwrap());
    assert!(turned(gap * 1.001).is_ok());
    let error = turned(gap * 0.999).unwrap_err();
    let off = matches!(
        error,
        RevolveError::Invalid { error: GeometricError::Misfit(misfit), .. }
            if misfit.kind == MisfitKind::PcurveOffCurve
    );
    assert!(off, "{error:?}");
}

/// A flat side between two splines is a ring whichever way it runs, also when it is only
/// a little longer than the linear tolerance and the splines end and start across gaps
/// that lean towards each other. Which circle is the hole is judged from the flat itself,
/// not from where the splines are.
#[test]
fn a_short_flat_between_splines_that_lean_towards_each_other() {
    let leaning = |length: f64, gap: f64, outward: bool| {
        let (near, far) = (1.0, 1.0 + length * limit());
        let lean = gap * limit();
        if outward {
            vec![
                bezier(&[[0.0, 0.0], [1.0, 0.0], [near + lean, 1.0]]),
                line(at(near, 1.0), at(far, 1.0)),
                bezier(&[[far - lean, 1.0], [3.0, 1.0], [3.0, 3.0]]),
                line(at(3.0, 3.0), at(0.0, 3.0)),
                line(at(0.0, 3.0), at(0.0, 0.0)),
            ]
        } else {
            vec![
                bezier(&[[0.0, 0.0], [3.0, 0.0], [far - lean, 1.0]]),
                line(at(far, 1.0), at(near, 1.0)),
                bezier(&[[near + lean, 1.0], [1.0, 3.0], [0.0, 3.0]]),
                line(at(0.0, 3.0), at(0.0, 0.0)),
            ]
        }
    };
    for outward in [false, true] {
        let ring = counts(built(&profile(leaning(1.5, 0.0, outward))).body());
        for length in [1.2, 1.5, 1.7] {
            for gap in [0.5, 0.7, 0.9] {
                let turned = built(&profile(leaning(length, gap, outward)));
                assert_eq!(counts(turned.body()), ring, "{length} {gap} {outward}");
            }
        }
    }
}

/// Wherever the source runs out, the error is the same.
#[test]
fn a_solid_with_poles_from_a_source_that_runs_out_of_ids() {
    let out = RevolveError::Layered(LayeredError::Topology(TopologyError::IdsExhausted));
    let axis = upright();
    for outline in [sphere(), dome(), bead()] {
        let profile = profile(outline.curves);
        let turned = |ids| {
            let tolerance = Tolerance::default();
            revolve_solid(&profile, axis.origin, axis.direction, TAU, tolerance, ids)
        };
        let fresh = IdSource::new();
        turned(fresh.clone()).unwrap();
        let needed = fresh.last().unwrap().get();
        assert!(turned(source_with(needed)).is_ok());
        for left in 0..needed {
            assert_eq!(turned(source_with(left)).unwrap_err(), out, "{left}");
        }
    }
}

/// The same profile gives the same solid, IDs included.
#[test]
fn a_turn_with_poles_repeats() {
    for outline in outlines() {
        let profile = profile(outline.curves);
        let record = || {
            let record = built(&profile).body().record().unwrap();
            serde_json::to_string(&record).unwrap()
        };
        assert_eq!(record(), record(), "{}", outline.name);
    }
}
