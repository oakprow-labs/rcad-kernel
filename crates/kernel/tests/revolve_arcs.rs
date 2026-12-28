//! Arcs turned into spheres and tori (P4-27). Volumes and areas are by hand and by
//! Pappus's theorems. The oracle for counts is P4-26's body of the same profile with
//! each arc given as a spline, whose surface is P4-8's.

use crate::extrude::{arc, at, counts, disc, line, placed, profile};
use crate::extrude_holes::genus;
use crate::revolve::{Axis, upright};
use crate::revolve_boundaries::{refused, revolve};
use crate::revolve_cones::{markers, surfaces};
use crate::revolve_on_axis::check_valid_with;
use crate::revolve_poles::{assert_flux, bezier};
use crate::revolve_rims::assert_rims;
use crate::revolve_ring::{assert_area, assert_moved_and_inverted, assert_volume_and_error};
use crate::round_trip::round_trip_unmeasured;
use construct::{ConstructError, Profile, ProfileCurve};
use geometry::{
    Circle, Cone, Curve, Frame, GeometryError, ParameterRange, Point3, RigidTransform, Sphere,
    Torus, Vector3,
};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_kernel::{LayeredBody, RevolveError, revolve_solid};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::placements::Placements;
use topology::IdSource;

struct Case {
    name: &'static str,
    curves: Vec<ProfileCurve>,
    /// The volume and the area of the full turn.
    volume: f64,
    area: f64,
    /// Spheres and tori.
    round: [usize; 2],
    genus: usize,
    /// The markers of a full turn.
    poles: usize,
}

/// The arc about `[x, y]` from one latitude to another, down as well as up.
fn bow(centre: [f64; 2], radius: f64, from: f64, to: f64) -> ProfileCurve {
    let centre = at(centre[0], centre[1]);
    if from < to {
        return ProfileCurve::Circle(arc(centre, radius, from, to));
    }
    let (down, x) = (Vector3::new(0.0, 0.0, -1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(centre, down, x, Tolerance::default()).unwrap();
    let domain = ParameterRange::new(-from, -to).unwrap();
    ProfileCurve::Circle(Circle::new(frame, radius, domain, Tolerance::default()).unwrap())
}

fn straight(from: [f64; 2], to: [f64; 2]) -> ProfileCurve {
    line(at(from[0], from[1]), at(to[0], to[1]))
}

/// Straight edges through `corners`.
fn path(corners: &[[f64; 2]]) -> Vec<ProfileCurve> {
    corners.windows(2).map(|w| straight(w[0], w[1])).collect()
}

fn outline(parts: Vec<Vec<ProfileCurve>>) -> Vec<ProfileCurve> {
    parts.concat()
}

fn cases() -> Vec<Case> {
    let case = |name, curves, [volume, area]: [f64; 2], round, poles| Case {
        name,
        curves,
        volume,
        area,
        round,
        genus: 0,
        poles,
    };
    let ring = |name, curves, measured, round| Case {
        genus: 1,
        ..case(name, curves, measured, round, 0)
    };
    // The latitude of a point 4 out and 3 up.
    let up = 0.75_f64.atan();
    let squared = PI * PI;
    vec![
        case(
            "ball",
            vec![
                bow([0.0, 0.0], 2.0, -FRAC_PI_2, FRAC_PI_2),
                straight([0.0, 2.0], [0.0, -2.0]),
            ],
            [32.0 * PI / 3.0, 16.0 * PI],
            [1, 0],
            2,
        ),
        case(
            "half ball",
            outline(vec![
                path(&[[0.0, 0.0], [3.0, 0.0]]),
                vec![bow([0.0, 0.0], 3.0, 0.0, FRAC_PI_2)],
                path(&[[0.0, 3.0], [0.0, 0.0]]),
            ]),
            [18.0 * PI, 27.0 * PI],
            [1, 0],
            1,
        ),
        case(
            "cap",
            outline(vec![
                path(&[[0.0, 3.0], [4.0, 3.0]]),
                vec![bow([0.0, 0.0], 5.0, up, FRAC_PI_2)],
                path(&[[0.0, 5.0], [0.0, 3.0]]),
            ]),
            [52.0 * PI / 3.0, 36.0 * PI],
            [1, 0],
            1,
        ),
        case(
            "lens",
            vec![
                bow([0.0, 3.0], 5.0, -FRAC_PI_2, -up),
                bow([0.0, -3.0], 5.0, up, FRAC_PI_2),
                straight([0.0, 2.0], [0.0, -2.0]),
            ],
            [104.0 * PI / 3.0, 40.0 * PI],
            [2, 0],
            2,
        ),
        case(
            "bullet",
            outline(vec![
                path(&[[0.0, 0.0], [2.0, 0.0], [2.0, 3.0]]),
                vec![bow([0.0, 3.0], 2.0, 0.0, FRAC_PI_2)],
                path(&[[0.0, 5.0], [0.0, 0.0]]),
            ]),
            [52.0 * PI / 3.0, 24.0 * PI],
            [1, 0],
            1,
        ),
        case(
            "zone",
            outline(vec![
                path(&[[0.0, -3.0], [4.0, -3.0]]),
                vec![bow([0.0, 0.0], 5.0, -up, up)],
                path(&[[4.0, 3.0], [0.0, 3.0], [0.0, -3.0]]),
            ]),
            [132.0 * PI, 92.0 * PI],
            [1, 0],
            0,
        ),
        case(
            "cone under a cap",
            outline(vec![
                path(&[[0.0, 0.0], [4.0, 3.0]]),
                vec![bow([0.0, 0.0], 5.0, up, FRAC_PI_2)],
                path(&[[0.0, 5.0], [0.0, 0.0]]),
            ]),
            [16.0 * PI + 52.0 * PI / 3.0, 40.0 * PI],
            [1, 0],
            2,
        ),
        // The tube is wider than its ring.
        case(
            "rounded pin",
            outline(vec![
                path(&[[0.0, 0.0], [3.0, 0.0]]),
                vec![bow([1.0, 0.0], 2.0, 0.0, FRAC_PI_2)],
                path(&[[1.0, 2.0], [0.0, 2.0], [0.0, 0.0]]),
            ]),
            [22.0 * PI / 3.0 + 2.0 * squared, 2.0 * squared + 18.0 * PI],
            [0, 1],
            0,
        ),
        // And as wide.
        case(
            "round-ended pin",
            outline(vec![
                path(&[[0.0, 0.0], [2.0, 0.0]]),
                vec![bow([1.0, 0.0], 1.0, 0.0, FRAC_PI_2)],
                path(&[[1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]),
            ]),
            [
                PI * (1.0 + FRAC_PI_2 + 2.0 / 3.0),
                TAU * (FRAC_PI_2 + 1.0) + 5.0 * PI,
            ],
            [0, 1],
            0,
        ),
        ring(
            "whole tube",
            vec![bow([5.0, 1.0], 2.0, 0.0, TAU)],
            [40.0 * squared, 40.0 * squared],
            [0, 1],
        ),
        ring(
            "outer half of a tube",
            vec![
                bow([3.0, 0.0], 1.0, -FRAC_PI_2, FRAC_PI_2),
                straight([3.0, 1.0], [3.0, -1.0]),
            ],
            [3.0 * squared + 4.0 * PI / 3.0, 6.0 * squared + 16.0 * PI],
            [0, 1],
        ),
        ring(
            "inner half of a tube",
            vec![
                bow([3.0, 0.0], 1.0, FRAC_PI_2, 1.5 * PI),
                straight([3.0, -1.0], [3.0, 1.0]),
            ],
            [3.0 * squared - 4.0 * PI / 3.0, 6.0 * squared + 8.0 * PI],
            [0, 1],
        ),
        // Two arcs of one circle, on the outer part and the inner.
        ring(
            "tube in two pieces",
            vec![
                bow([5.0, 1.0], 2.0, -1.0, 2.0),
                bow([5.0, 1.0], 2.0, 2.0, TAU - 1.0),
            ],
            [40.0 * squared, 40.0 * squared],
            [0, 2],
        ),
        // The groove is on the inner part of its tube, and its front faces away from
        // the tube.
        ring(
            "pulley",
            outline(vec![
                path(&[[1.0, -2.0], [3.0, -2.0], [3.0, -1.0]]),
                vec![bow([3.0, 0.0], 1.0, 1.5 * PI, FRAC_PI_2)],
                path(&[[3.0, 1.0], [3.0, 2.0], [1.0, 2.0], [1.0, -2.0]]),
            ]),
            [
                32.0 * PI - 3.0 * squared + 4.0 * PI / 3.0,
                16.0 * PI + 12.0 * PI + 8.0 * PI + 6.0 * squared - 4.0 * PI,
            ],
            [0, 1],
        ),
        // A bowl's inside faces its centre.
        case(
            "dished block",
            outline(vec![
                vec![bow([0.0, 5.0], 5.0, -FRAC_PI_2, -up)],
                path(&[[4.0, 2.0], [6.0, 2.0], [6.0, -1.0], [0.0, -1.0], [0.0, 0.0]]),
            ]),
            [
                108.0 * PI - 52.0 * PI / 3.0,
                20.0 * PI + 20.0 * PI + 36.0 * PI + 36.0 * PI,
            ],
            [1, 0],
            1,
        ),
    ]
}

fn as_spline(curve: &ProfileCurve) -> ProfileCurve {
    match curve {
        ProfileCurve::Circle(arc) => ProfileCurve::Spline(NurbsCurve::from_circle(arc).unwrap()),
        other => other.clone(),
    }
}

/// Not cut where the arcs of a spline circle meet: far from the origin rounding can look
/// like a crease there.
fn as_splines(curves: &[ProfileCurve]) -> Profile {
    let curves = curves.iter().map(as_spline).collect();
    Profile::new(curves, Vec::new(), 1e-6, Tolerance::default()).unwrap()
}

fn backwards(curves: &[ProfileCurve]) -> Vec<ProfileCurve> {
    let reversed = |curve: &ProfileCurve| match curve {
        ProfileCurve::Line(curve) => {
            let domain = curve.domain();
            let end = |t| curve.evaluate(t).unwrap();
            line(end(domain.end()), end(domain.start()))
        }
        ProfileCurve::Circle(curve) => {
            let (axes, domain) = (curve.frame(), curve.domain());
            let tolerance = Tolerance::default();
            let normal = axes.z_axis() * -1.0;
            let frame = Frame::new(axes.origin(), normal, axes.x_axis(), tolerance).unwrap();
            let domain = ParameterRange::new(-domain.end(), -domain.start()).unwrap();
            ProfileCurve::Circle(Circle::new(frame, curve.radius(), domain, tolerance).unwrap())
        }
        ProfileCurve::Spline(curve) => ProfileCurve::Spline(curve.reversed().unwrap()),
    };
    curves.iter().rev().map(reversed).collect()
}

/// Valid, saved and loaded, with spheres and tori for the arcs and the counts of the
/// spline body of the same profile.
fn check(axis: &Axis, curves: &[ProfileCurve], round: [usize; 2], angle: f64) -> LayeredBody {
    let given = profile(curves.to_vec());
    let built = axis.solid(&given, angle);
    let oracle = axis.solid(&as_splines(curves), angle);
    let body = built.body();
    assert_eq!(counts(body), counts(oracle.body()));
    assert_eq!(markers(body), markers(oracle.body()));
    let found = |body| [surfaces::<Sphere>(body), surfaces::<Torus>(body)];
    assert_eq!(found(body), round);
    assert_eq!(surfaces::<NurbsSurface>(body), 0);
    assert_eq!(surfaces::<NurbsSurface>(oracle.body()), round[0] + round[1]);
    check_valid_with(&built, curves.len(), markers(body));
    let loaded = round_trip_unmeasured(body, Tolerance::default());
    assert_eq!(found(&loaded), round);
    built
}

#[test]
fn a_full_turn_of_arcs_makes_spheres_and_tori() {
    for case in cases() {
        let built = check(&upright(), &case.curves, case.round, TAU);
        let body = built.body();
        assert_eq!(genus(body), case.genus, "{}", case.name);
        assert_eq!(markers(body), case.poles, "{}", case.name);
        assert_flux(body, case.volume, case.name);
        assert_volume_and_error(body, case.volume, case.name);
        assert_area(body, case.area, case.name);
    }
}

#[test]
fn a_part_turn_of_arcs_makes_spheres_and_tori() {
    for case in cases() {
        for angle in [1.0, FRAC_PI_2, 4.0] {
            let what = format!("{} {angle}", case.name);
            let built = check(&upright(), &case.curves, case.round, angle);
            assert_volume_and_error(built.body(), case.volume * angle / TAU, &what);
        }
    }
}

/// Worked by hand: a ball has a face, its seam and a vertex at each pole, and a whole
/// tube a face, two seams and a vertex.
#[test]
fn a_ball_and_a_whole_tube_have_one_face() {
    let expected = [("ball", [2, 1, 1, 1, 1]), ("whole tube", [1, 2, 1, 1, 1])];
    for (name, expected) in expected {
        let case = cases().into_iter().find(|case| case.name == name).unwrap();
        let built = upright().solid(&profile(case.curves), TAU);
        assert_eq!(counts(built.body()), expected, "{name}");
    }
}

#[test]
fn arcs_the_other_way_and_about_the_reversed_axis() {
    for case in cases() {
        for axis in [upright(), upright().reversed()] {
            for curves in [case.curves.clone(), backwards(&case.curves)] {
                for angle in [2.0, TAU] {
                    let built = check(&axis, &curves, case.round, angle);
                    let volume = case.volume * angle / TAU;
                    assert_volume_and_error(built.body(), volume, case.name);
                }
            }
        }
    }
}

/// About a tilted axis, up to 90 mm from the origin, and up to 1 km.
#[test]
fn arcs_placed_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for (mut places, near) in [
        (Placements::new(27, 10.0, fine).unwrap(), true),
        (
            Placements::new(28, 100.0, Tolerance::default()).unwrap(),
            false,
        ),
    ] {
        for turn in 0..3 {
            let to = RigidTransform::new(places.general());
            let still = [upright(), upright().reversed()][turn % 2];
            for case in cases() {
                let curves = case.curves.iter().map(|curve| placed(curve, &to)).collect();
                let given = profile(curves);
                for angle in [3.0, TAU] {
                    let built = still.moved(&to).solid(&given, angle);
                    let unmoved = still.solid(&profile(case.curves.clone()), angle);
                    let (body, unmoved) = (built.body(), unmoved.body());
                    assert_eq!(counts(body), counts(unmoved), "{}", case.name);
                    let found = [surfaces::<Sphere>(body), surfaces::<Torus>(body)];
                    assert_eq!(found, case.round, "{}", case.name);
                    check_valid_with(&built, given.outer().edges().len(), markers(unmoved));
                    if near {
                        let volume = case.volume * angle / TAU;
                        assert_volume_and_error(body, volume, case.name);
                    }
                }
            }
        }
    }
}

/// The circle between an arc's side and a spline side has the angle for its parameter,
/// and its p-curve on the spline side is fitted, as next to a cylinder.
#[test]
fn an_arc_next_to_a_spline() {
    // A ball of radius 2 on a parabola's skirt, and a tube against a parabola.
    let skirt = |round: ProfileCurve| {
        vec![
            straight([0.0, -2.0], [3.0, -2.0]),
            bezier(&[[3.0, -2.0], [2.0, -2.0], [2.0, 0.0]]),
            round,
            straight([0.0, 2.0], [0.0, -2.0]),
        ]
    };
    let tube = |round: ProfileCurve| vec![round, bezier(&[[4.0, 1.0], [2.0, 0.0], [4.0, -1.0]])];
    let ball = bow([0.0, 0.0], 2.0, 0.0, FRAC_PI_2);
    let half = bow([4.0, 0.0], 1.0, -FRAC_PI_2, FRAC_PI_2);
    for (given, spline, round, rims) in [
        (skirt(ball.clone()), skirt(as_spline(&ball)), [1, 0], 1),
        (tube(half.clone()), tube(as_spline(&half)), [0, 1], 2),
    ] {
        for angle in [1.0, TAU] {
            let built = upright().solid(&profile(given.clone()), angle);
            let oracle = upright().solid(&profile(spline.clone()), angle);
            let body = built.body();
            assert_eq!(counts(body), counts(oracle.body()));
            let found = [surfaces::<Sphere>(body), surfaces::<Torus>(body)];
            assert_eq!(found, round);
            check_valid_with(&built, given.len(), markers(oracle.body()));
            assert_rims(body, angle, rims, 5.0, "beside a spline");
            let volume = oracle.body().volume(&Default::default()).unwrap();
            assert_volume_and_error(body, volume.value(), "beside a spline");
            round_trip_unmeasured(body, Tolerance::default());
        }
    }
}

/// How far up the axis a profile is, to see that no gap in a body counts
/// times its distance from the origin.
const HEIGHTS: [f64; 2] = [0.0, 1000.0];

/// A centre less than the linear tolerance from the axis is on it (`<`), and the sphere
/// goes through the corners at the arc's ends. At the tolerance the arc makes a torus.
#[test]
fn an_arc_about_a_centre_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let up = 0.75_f64.atan();
    for (centre, ball) in [
        (-limit.next_down(), true),
        (limit / 3.0, true),
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        for y in HEIGHTS {
            let out = 4.0 + centre;
            let curves = outline(vec![
                path(&[[0.0, y - 3.0], [out, y - 3.0]]),
                vec![bow([centre, y], 5.0, -up, up)],
                path(&[[out, y + 3.0], [0.0, y + 3.0], [0.0, y - 3.0]]),
            ]);
            for angle in [2.0, TAU] {
                let round = if ball { [1, 0] } else { [0, 1] };
                let built = check(&upright(), &curves, round, angle);
                // The integral of the squared radius over the height, by hand.
                let squares = if ball {
                    6.0 * out * out + 6.0 * 9.0 - 18.0
                } else {
                    let across = 12.0 + 25.0 * 0.6_f64.asin();
                    132.0 + 2.0 * centre * across + 6.0 * centre * centre
                };
                let what = format!("{centre:e} {y} {angle}");
                assert_volume_and_error(built.body(), angle / 2.0 * squares, &what);
                // The same a metre to the side of the caps' planes.
                let (mut body, _) = built.into_parts();
                let aside = Point3::new(700.0, 0.0, 900.0);
                let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
                let tolerance = Tolerance::default();
                let aside = RigidTransform::new(Frame::new(aside, z, x, tolerance).unwrap());
                body.transform(&aside, tolerance).unwrap();
                assert_volume_and_error(&body, angle / 2.0 * squares, &what);
            }
        }
    }
}

/// The same with both ends of the arc on the axis: a ball about a centre on the axis.
#[test]
fn a_half_circle_about_a_centre_beside_the_axis() {
    // The corners are the arc's ends, which are worked out, so they are a little under.
    let under = Tolerance::default().linear() * (1.0 - 1e-9);
    for centre in [-under, under / 3.0, under] {
        for y in HEIGHTS {
            let half = bow([centre, y], 2.0, -FRAC_PI_2, FRAC_PI_2);
            let back = straight([centre / 2.0, y + 2.0], [centre / 2.0, y - 2.0]);
            let curves = vec![half, back];
            for angle in [2.0, TAU] {
                let built = check(&upright(), &curves, [1, 0], angle);
                let volume = angle * 16.0 / 3.0;
                assert_volume_and_error(built.body(), volume, &format!("{centre:e} {y}"));
            }
        }
    }
}

/// An arc about a centre off the axis can't make a ball. At the linear tolerance and
/// over it, the ends that go on to the axis make its torus reach it. By a full turn the
/// gap between the arc's end and the wall is found first: one of the two is on the axis.
#[test]
fn a_half_circle_with_its_centre_at_the_tolerance_or_more_from_the_axis_is_no_ball() {
    let limit = Tolerance::default().linear();
    for centre in [limit, limit.next_up(), -limit] {
        let half = bow([centre, 0.0], 2.0, -FRAC_PI_2, FRAC_PI_2);
        let back = straight([centre / 2.0, 2.0], [centre / 2.0, -2.0]);
        let curves = vec![half, back];
        for angle in [2.0, TAU] {
            let error = refused(&profile(curves.clone()), angle);
            if angle == TAU && centre > 0.0 {
                assert!(
                    matches!(error, RevolveError::TouchesAxis { .. }),
                    "{error:?}"
                );
            } else {
                assert_reaches_axis(&error, 0);
            }
        }
    }
}

/// The ball of radius 2 above its equator, with what is nearer the axis than `near`
/// taken out by a wall. A corner less than the linear tolerance from the axis is on it
/// (`<`), and so is that wall.
#[test]
fn a_corner_of_a_sphere_at_the_linear_tolerance_from_the_axis() {
    let limit = Tolerance::default().linear();
    let outline = |near: f64| {
        let high = (4.0 - near * near).sqrt();
        vec![
            straight([near, 0.0], [2.0, 0.0]),
            bow([0.0, 0.0], 2.0, 0.0, high.atan2(near)),
            straight([near, high], [near, 0.0]),
        ]
    };
    for (near, on_axis) in [
        (limit / 2.0, true),
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
        (2.0 * limit, false),
    ] {
        for angle in [2.0, TAU] {
            let curves = outline(near);
            let built = upright().solid(&profile(curves.clone()), angle);
            let body = built.body();
            assert_eq!(surfaces::<Sphere>(body), 1);
            check_valid_with(&built, 3, usize::from(on_axis));
            let full = angle == TAU;
            assert_eq!(genus(body), usize::from(full && !on_axis), "{near:e}");
            let squares = if on_axis { 4.0 } else { 4.0 - near * near };
            let volume = angle / 3.0 * squares.powf(1.5);
            assert_volume_and_error(body, volume, &format!("{near:e} {angle}"));
        }
    }
}

/// An arc's end is worked out, and rounding can put it on the other side of the
/// tolerance than the corner. The corner decides.
#[test]
fn a_pole_is_where_the_corner_says_and_not_where_the_arc_rounds_to() {
    let limit = Tolerance::default().linear();
    let (mut over, mut under) = (0, 0);
    for k in 1..=60 {
        let radius = f64::from(k) / 7.0;
        for near in [limit.next_down(), limit] {
            let on_axis = near < limit;
            let high = (radius * radius - near * near).sqrt();
            let round = bow([0.0, 0.0], radius, 0.0, high.atan2(near));
            let ProfileCurve::Circle(arc) = &round else {
                unreachable!("it is an arc")
            };
            let end = arc.evaluate(arc.domain().end()).unwrap().x;
            over += usize::from(on_axis && end >= limit);
            under += usize::from(!on_axis && end < limit);
            let curves = vec![
                straight([near, 0.0], [radius, 0.0]),
                round,
                straight([near, high], [near, 0.0]),
            ];
            let built = upright().solid(&profile(curves), TAU);
            assert_eq!(markers(built.body()), usize::from(on_axis), "{radius}");
            assert_eq!(genus(built.body()), usize::from(!on_axis), "{radius}");
        }
    }
    assert!(over > 0 && under > 0, "{over} {under}");
}

fn assert_reaches_axis(error: &RevolveError, at: usize) {
    let reaches = matches!(
        error,
        RevolveError::Side {
            segment,
            error: ConstructError::Geometry(GeometryError::TorusReachesAxis { distance }),
            ..
        } if *segment == at && *distance <= Tolerance::default().linear()
    );
    assert!(reaches, "{error:?}");
}

/// A tube as wide as its ring or wider is built on its outer part. One that gets to the
/// inner part is an error, as is one that ends on the axis.
#[test]
fn a_tube_that_reaches_its_inner_part_is_refused() {
    let tip = |ring: f64| (-ring / 2.0).acos();
    // From the widest circle to the axis, for a tube of radius 2 about each ring.
    for ring in [2.0, 1.0, 1e-3] {
        let high = 2.0 * tip(ring).sin();
        let mut curves = path(&[[0.0, 0.0], [ring + 2.0, 0.0]]);
        curves.push(bow([ring, 0.0], 2.0, 0.0, tip(ring)));
        if high > 0.1 {
            curves.push(straight([0.0, high], [0.0, 0.0]));
        } else {
            // The whole upper half, with nothing left of the base's corner.
            curves.remove(0);
            curves.push(straight([0.0, 0.0], [ring + 2.0, 0.0]));
        }
        let at = curves
            .iter()
            .position(|curve| matches!(curve, ProfileCurve::Circle(_)));
        assert_reaches_axis(&refused(&profile(curves), 1.0), at.unwrap());
    }
    // An arc about a centre past the axis is all on the inner part.
    let up = 0.5_f64.acos();
    let curves = vec![
        bow([-1.0, 0.0], 2.0, -up, up),
        straight([0.0, 2.0 * up.sin()], [0.0, -2.0 * up.sin()]),
    ];
    assert_reaches_axis(&refused(&profile(curves.clone()), TAU), 0);
    // Given as a spline it is built.
    let built = upright().solid(&as_splines(&curves), TAU);
    check_valid_with(&built, 2, 2);
}

/// A barrel bulged about a centre past the axis is refused though it is 3 from the axis
/// or more. Given as a spline it is built.
#[test]
fn a_barrel_about_a_centre_past_the_axis_is_built_only_as_a_spline() {
    let up = 0.8_f64.acos();
    let curves = outline(vec![
        vec![bow([-1.0, 0.0], 5.0, -up, up)],
        path(&[[3.0, 3.0], [0.0, 3.0], [0.0, -3.0], [3.0, -3.0]]),
    ]);
    // The integral of (sqrt(25 - y^2) - 1)^2 over the height.
    let volume = PI * (138.0 - 24.0 - 50.0 * 0.6_f64.asin());
    for angle in [1.0, TAU] {
        assert_reaches_axis(&refused(&profile(curves.clone()), angle), 0);
        let built = upright().solid(&as_splines(&curves), angle);
        check_valid_with(&built, 4, 0);
        assert_volume_and_error(built.body(), volume * angle / TAU, "barrel");
    }
}

/// A very small arc tilted out of the plane by less than the linear tolerance is also
/// narrower than its torus, and with that it can be off it by the tolerance.
#[test]
fn a_small_tilted_arc_that_is_off_its_torus_by_the_linear_tolerance() {
    let tilt = 0.6_f64;
    let normal = Vector3::new(0.0, tilt.sin(), tilt.cos());
    let x = Vector3::new(1.0, 0.0, 0.0);
    // How far off its torus the arc is, in linear tolerances. It is 0.955 of that out of
    // the plane.
    for (off, built) in [(1.0 - 1e-3, true), (1.0 + 1e-3, false), (1.03, false)] {
        let radius = off * Tolerance::default().linear() / (2.0 * (tilt / 2.0).sin());
        let frame = Frame::new(at(1.0, 0.0), normal, x, Tolerance::default()).unwrap();
        // Just over half the circle, for a corner of its control polygon in the middle.
        let half = FRAC_PI_2 + 1e-3;
        let domain = ParameterRange::new(-half, half).unwrap();
        let round = Circle::new(frame, radius, domain, Tolerance::default()).unwrap();
        let [low, high] = [-half, half].map(|t| round.evaluate(t).unwrap());
        // A slab as wide as the arc, with a point for its inner end.
        let inwards = |point: Point3| point - x * 1e-3;
        let tip = at(0.998, 0.0);
        let curves = vec![
            ProfileCurve::Circle(round),
            line(high, inwards(high)),
            line(inwards(high), tip),
            line(tip, inwards(low)),
            line(inwards(low), low),
        ];
        let made = revolve(&profile(curves), 1.0, Tolerance::default());
        if built {
            let made = made.unwrap();
            assert_eq!(surfaces::<Torus>(made.body()), 1);
            check_valid_with(&made, 5, 0);
        } else {
            let error = made.unwrap_err();
            let unsupported = matches!(error, RevolveError::UnsupportedSide { segment: 0, .. });
            assert!(unsupported, "{off}: {error:?}");
        }
    }
}

/// A tube's end that rounds clear of the axis, with its corner on it, reaches the axis.
#[test]
fn a_tube_with_its_corner_on_the_axis_is_refused_wherever_the_arc_rounds_to() {
    let limit = Tolerance::default().linear();
    let near = limit.next_down();
    let mut over = 0;
    for k in 1..=60 {
        let ring = f64::from(k) / 61.0;
        let end = ((near - ring) / 1.0).acos();
        let high = end.sin();
        let round = bow([ring, 0.0], 1.0, 0.0, end);
        let ProfileCurve::Circle(arc) = &round else {
            unreachable!("it is an arc")
        };
        over += usize::from(arc.evaluate(arc.domain().end()).unwrap().x > limit);
        let curves = vec![
            straight([near, 0.0], [ring + 1.0, 0.0]),
            round,
            straight([near, high], [near, 0.0]),
        ];
        assert_reaches_axis(&refused(&profile(curves), 1.0), 1);
    }
    assert!(over > 0);
}

/// A whole circle whose nearest point is at the linear tolerance from the axis touches
/// it (`<=`).
#[test]
fn a_whole_tube_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for (gap, clear) in [
        (0.0, false),
        (1.0 - 1e-6, false),
        (1.0 + 1e-6, true),
        (2.0, true),
    ] {
        let ring = 2.0 + gap * limit;
        let tube = profile(vec![bow([ring, 0.0], 2.0, 0.0, TAU)]);
        for angle in [1.0, TAU] {
            if clear {
                let built = upright().solid(&tube, angle);
                assert_eq!(surfaces::<Torus>(built.body()), 1);
                let volume = angle * 4.0 * PI * ring;
                assert_volume_and_error(built.body(), volume, &format!("{gap}"));
            } else {
                assert_reaches_axis(&refused(&tube, angle), 0);
            }
        }
    }
}

#[test]
fn a_circle_across_the_axis_is_refused() {
    let error = refused(&profile(disc().curves), 1.0);
    let crosses = RevolveError::Construct(ConstructError::ProfileCrossesAxis);
    assert_eq!(error, crosses);
}

/// Wherever a whole circle starts, its point nearest the axis is found. No start is past
/// the axis itself.
#[test]
fn a_circle_across_the_axis_is_refused_wherever_it_starts() {
    for quarter in 0..4 {
        let start = 1.3 + f64::from(quarter) * FRAC_PI_2;
        let round = profile(vec![bow([0.5, 0.0], 1.0, start, start + TAU)]);
        let crosses = RevolveError::Construct(ConstructError::ProfileCrossesAxis);
        assert_eq!(refused(&round, 1.0), crosses, "{start}");
    }
}

/// An arc that bows out past its ends counts with all of it: for the farthest point,
/// for the side of the axis and for whether it is on the axis.
#[test]
fn the_bow_of_an_arc_counts_and_not_only_its_ends() {
    let limit = Tolerance::default().linear();
    // From end to end 0.2 from the axis, and bowed across it by 0.1.
    let half = 0.6_f64;
    let across = vec![
        straight([0.2, -half], [3.0, -half]),
        straight([3.0, -half], [3.0, half]),
        straight([3.0, half], [0.2, half]),
        bow(
            [0.4, 0.0],
            (0.04_f64 + 0.36).sqrt(),
            PI - 3.0_f64.atan(),
            PI + 3.0_f64.atan(),
        ),
    ];
    let crosses = RevolveError::Construct(ConstructError::ProfileCrossesAxis);
    assert_eq!(refused(&profile(across), 1.0), crosses);
    // Along the axis from [0, 2] to [0, 0], bowed out by more or less than the
    // tolerance: under it the arc is on the axis, and it sweeps nothing.
    for (bowed, on_axis) in [(1.0 - 1e-3, true), (1.0 + 1e-3, false)] {
        let sagitta = bowed * limit;
        let radius = 0.5 / sagitta + sagitta / 2.0;
        let half = (1.0 / radius).asin();
        let mut curves = path(&[[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]]);
        curves.push(bow([radius - sagitta, 1.0], radius, PI - half, PI + half));
        // Bowed to the other side is as near the axis.
        let built = revolve(&profile(curves), TAU, Tolerance::default());
        if on_axis {
            let built = built.unwrap();
            assert_eq!(counts(built.body()), [2, 3, 3, 3, 1]);
            assert_volume_and_error(built.body(), 18.0 * PI, "an arc on the axis");
        } else {
            assert_eq!(built.unwrap_err(), crosses);
        }
    }
}

/// Arcs whose corners are past the axis, further from it than their ends: which side
/// the profile is on goes by the arcs.
#[test]
fn an_arc_bowed_in_to_the_axis_whose_corner_is_past_it() {
    let half = 0.78_f64;
    let (near, high) = (1.05 - half.cos(), half.sin());
    let curves = vec![
        bow([1.05, 0.0], 1.0, PI + half, PI - half),
        straight([near, high], [near + 0.01, high]),
        straight([near + 0.01, high], [near + 0.01, -high]),
        straight([near + 0.01, -high], [near, -high]),
    ];
    for angle in [1.0, TAU] {
        let built = upright().solid(&profile(curves.clone()), angle);
        check_valid_with(&built, 4, 0);
        assert_eq!(surfaces::<Torus>(built.body()), 1);
        // The integral of the squares of the radii over the height: outside less inside.
        let outer = 2.0 * high * (near + 0.01).powi(2);
        let segment = half + half.sin() * half.cos();
        let inner =
            2.0 * high * 1.05 * 1.05 - 2.0 * 1.05 * segment + 2.0 * (high - high.powi(3) / 3.0);
        assert_volume_and_error(built.body(), angle / 2.0 * (outer - inner), "bowed in");
    }
}

/// An axis out of the profile's plane, or leaning across it, by under the linear
/// tolerance: the same sides as the plane holds, and near the spline body's volume.
#[test]
fn an_axis_a_little_out_of_the_plane_of_an_arc() {
    for case in cases() {
        let spline = as_splines(&case.curves);
        let given = profile(case.curves);
        for (offset, lean) in [(4e-6, 0.0), (0.0, 5e-7), (-2e-6, 5e-7)] {
            let axis = Axis {
                origin: Point3::new(0.0, 0.0, offset),
                direction: Vector3::new(0.0, 1.0, lean),
                ..upright()
            };
            for angle in [2.0, TAU] {
                let what = format!("{} {offset:e} {lean:e} {angle}", case.name);
                let built = axis.solid(&given, angle);
                let oracle = axis.solid(&spline, angle);
                let body = built.body();
                assert_eq!(counts(body), counts(oracle.body()), "{what}");
                let found = [surfaces::<Sphere>(body), surfaces::<Torus>(body)];
                assert_eq!(found, case.round, "{what}");
                let edges = given.outer().edges().len();
                check_valid_with(&built, edges, markers(oracle.body()));
                let found = body.volume(&Default::default()).unwrap().value();
                let expected = case.volume * angle / TAU;
                assert!(
                    (found - expected).abs() < 1e-5 * expected,
                    "{what}: {found}"
                );
            }
        }
    }
}

/// The arc of a sphere about a moved centre still meets the edges beside it, also where
/// the profile is out of the axis's plane. If that puts the centre the linear tolerance
/// or more from the axis, the side is refused.
#[test]
fn an_arc_about_a_moved_centre_keeps_its_corners() {
    let limit = Tolerance::default().linear();
    let up = 0.75_f64.atan();
    for (centre, offset, built) in [(0.3, 0.3, true), (0.7, 0.7, true), (0.8, 0.8, false)] {
        let (centre, offset) = (centre * limit, offset * limit);
        let out = 4.0 + centre;
        let corners = [[0.0, -3.0], [out, -3.0], [out, 3.0], [0.0, 3.0]];
        let curves = outline(vec![
            path(&corners[..2]),
            vec![bow([centre, 0.0], 5.0, -up, up)],
            path(&[corners[2], corners[3], corners[0]]),
        ]);
        let axis = Axis {
            origin: Point3::new(0.0, 0.0, offset),
            ..upright()
        };
        let given = profile(curves);
        if !built {
            let ids = IdSource::new();
            let tolerance = Tolerance::default();
            let made = revolve_solid(&given, axis.origin, axis.direction, 2.0, tolerance, ids);
            let refused = matches!(made, Err(RevolveError::UnsupportedSide { segment: 1, .. }));
            assert!(refused, "{:?}", made.map(|_| ()));
            continue;
        }
        let made = axis.solid(&given, 2.0);
        check_valid_with(&made, 4, 0);
        for [x, y] in &corners[1..3] {
            let corner = at(*x, *y);
            let mut found = made.body().vertices().iter();
            let there = found.any(|(_, v)| (v.position() - corner).length() < 1e-9);
            assert!(there, "{centre:e}: {corner:?}");
        }
    }
}

/// A corner past the axis by less than the linear tolerance, and out of the plane so
/// that it is that far or more from the axis, is past its sphere's pole. It is refused
/// as a line is there.
#[test]
fn an_arc_past_its_pole_and_clear_of_the_axis_is_unsupported() {
    let limit = Tolerance::default().linear();
    let (past, offset) = (0.5 * limit, 0.92 * limit);
    let top = FRAC_PI_2 + past / 5.0;
    let up = 0.75_f64.atan();
    let curves = outline(vec![
        path(&[[-past, 3.0], [4.0, 3.0]]),
        vec![bow([0.0, 0.0], 5.0, up, top)],
        path(&[[-past, 5.0 * top.sin()], [-past, 3.0]]),
    ]);
    let axis = Axis {
        origin: Point3::new(0.0, 0.0, offset),
        ..upright()
    };
    let (given, ids) = (profile(curves), IdSource::new());
    let tolerance = Tolerance::default();
    let made = revolve_solid(&given, axis.origin, axis.direction, 2.0, tolerance, ids);
    let refused = matches!(made, Err(RevolveError::UnsupportedSide { segment: 1, .. }));
    assert!(refused, "{:?}", made.map(|_| ()));
}

/// A whole circle whose angle starts anywhere, so that rounding can make its turn on the
/// torus longer than a whole one.
#[test]
fn a_whole_tube_that_starts_anywhere() {
    for k in 0..60 {
        // The rounding grows with the angle.
        let start = f64::from(k) * 0.37 - 11.0 + [0.0, 170.0, -200.0][k as usize % 3];
        for curve in [
            bow([5.0, 1.0], 2.0, start, start + TAU),
            bow([5.0, 1.0], 2.0, start + TAU, start),
        ] {
            let built = upright().solid(&profile(vec![curve]), TAU);
            assert_eq!(counts(built.body()), [1, 2, 1, 1, 1], "{start}");
            assert_volume_and_error(built.body(), 40.0 * PI * PI, "whole tube");
        }
    }
}

/// An arc that is drawn on to a sphere about a moved centre starts at its corner but for
/// rounding, also where the corner is clear of the axis by not much more.
#[test]
fn an_arc_from_a_corner_only_just_clear_of_the_axis() {
    let limit = Tolerance::default().linear();
    let near = limit * (1.0 + 1e-10);
    for k in 1..=40 {
        // A shallow dish from the corner to 3 out, about a centre `high` up.
        let (centre, high) = (3e-6, 4.0 + 3.0 * f64::from(k));
        let radius = high.hypot(near - centre);
        let out = 3.0 - centre;
        let rim = high - (radius * radius - out * out).sqrt();
        // It starts at the angle 0, so that no rounded sine decides where the corner is.
        let to_corner = Vector3::new(near - centre, -high, 0.0);
        let turned = (rim - high).atan2(out) + high.atan2(near - centre);
        let up = Vector3::new(0.0, 0.0, 1.0);
        let tolerance = Tolerance::default();
        let frame = Frame::new(at(centre, high), up, to_corner, tolerance).unwrap();
        let domain = ParameterRange::new(0.0, turned).unwrap();
        let dish = Circle::new(frame, radius, domain, tolerance).unwrap();
        let curves = vec![
            ProfileCurve::Circle(dish),
            straight([3.0, rim], [3.0, 5.0]),
            straight([3.0, 5.0], [near, 5.0]),
            straight([near, 5.0], [near, 0.0]),
        ];
        for angle in [2.0, TAU] {
            let built = upright().solid(&profile(curves.clone()), angle);
            assert_eq!(surfaces::<Sphere>(built.body()), 1);
            check_valid_with(&built, 4, 0);
        }
    }
}

/// An end just clear of the axis by being out of the plane, and the other end on the
/// axis: the plane the arc is drawn in does not turn to go through the nearer end.
#[test]
fn a_ball_with_one_end_a_little_clear_of_the_axis() {
    let limit = Tolerance::default().linear();
    let axis = Axis {
        origin: Point3::new(0.0, 0.0, 3e-6),
        ..upright()
    };
    let near = 0.99 * limit;
    // A block with half a ball taken out of the side at the axis.
    let curves = outline(vec![
        path(&[[0.0, -2.0], [3.0, -2.0], [3.0, 2.0], [near, 2.0]]),
        vec![bow([0.0, 0.0], 2.0, (near / 2.0).acos(), -FRAC_PI_2)],
    ]);
    let given = profile(curves);
    for angle in [2.0, 4.0] {
        let built = axis.solid(&given, angle);
        check_valid_with(&built, 4, 1);
        let volume = built.body().volume(&Default::default()).unwrap().value();
        let expected = angle / 2.0 * (36.0 - 32.0 / 3.0);
        assert!(
            (volume / expected - 1.0).abs() < 1e-5,
            "{volume} {expected}"
        );
    }
}

/// Across a gap the arc can end on the axis or clear of it. If it ends the tolerance or
/// more from the axis, it is not drawn to it.
#[test]
fn an_arc_that_ends_across_a_gap_from_the_axis() {
    let limit = Tolerance::default().linear();
    let loose = Tolerance::new(1e-3, 1e-11).unwrap();
    for (near, pole) in [
        (0.9 * limit, true),
        (1.1 * limit, false),
        (50.0 * limit, false),
    ] {
        let end = (near / 2.0).acos();
        let curves = vec![
            straight([0.0, 0.0], [2.0, 0.0]),
            bow([0.0, 0.0], 2.0, 0.0, end),
            straight([0.0, 2.0], [0.0, 0.0]),
        ];
        let given = Profile::new(curves, Vec::new(), loose.angular(), loose).unwrap();
        let built = revolve(&given, TAU, Tolerance::default());
        if pole {
            let built = built.unwrap();
            check_valid_with(&built, 3, 1);
            assert_volume_and_error(built.body(), 16.0 * PI / 3.0, "across a gap");
        } else {
            let error = built.unwrap_err();
            let touches = matches!(error, RevolveError::TouchesAxis { corner: 0, .. });
            assert!(touches, "{near:e}: {error:?}");
        }
    }
}

/// The cone under a cap, small and large, and with the arc's centre a little off the
/// axis.
#[test]
fn arcs_of_any_size_beside_slanted_lines() {
    for size in [1e-3, 1.0, 50.0] {
        for centre in [0.0, 3e-6] {
            let (x, y) = (4.0 * size + centre, 3.0 * size);
            let up = 0.75_f64.atan();
            let cap = bow([centre, 0.0], 5.0 * size, up, FRAC_PI_2);
            let curves = vec![
                straight([0.0, 0.0], [x, y]),
                cap,
                straight([0.0, 5.0 * size], [0.0, 0.0]),
            ];
            let built = upright().solid(&profile(curves), TAU);
            let body = built.body();
            check_valid_with(&built, 3, 2);
            assert_eq!([surfaces::<Sphere>(body), surfaces::<Cone>(body)], [1, 1]);
            let volume = body.volume(&Default::default()).unwrap().value();
            let expected = 100.0 / 3.0 * PI * size.powi(3);
            // The centre moves the surface by about as much.
            let error = 1e-12 + 2.0 * centre / size;
            assert!((volume / expected - 1.0).abs() < error, "{size} {centre}");
        }
    }
}

#[test]
fn spheres_and_tori_keep_their_measures_moved_and_inverted() {
    for case in cases() {
        let built = check(&upright(), &case.curves, case.round, TAU);
        let exact = [case.volume, case.area];
        assert_moved_and_inverted(built.body(), exact, case.name);
    }
}
