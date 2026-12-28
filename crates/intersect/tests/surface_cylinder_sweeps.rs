//! Random pairs of cylinders with a closed form, radii of 1e-2 to 1e4 mm and
//! up to 10 m from the origin. A pair of parallel axes is built round a point
//! chosen on both circles, and the ellipses of a meeting pair are checked
//! against the height at which each ruling of one cylinder meets the other.

use crate::fixtures::{cylinder, frame, range, tol};
use crate::support::{CheckOptions, check_intersection};
use crate::surface_common::{Rng, all_ends, assert_same_ends, ends, solve};
use crate::surface_plane_cylinder_conics::distance_to;
use geometry::{Cylinder, ParameterRange, Point3, RigidTransform, Surface, Vector3};
use rcad_intersect::{Contact, SurfaceIntersection};
use std::f64::consts::{PI, TAU};

/// How far past a bound a point may be, or must be short of one for the
/// oracle to ask for it, in millimetres.
const MARGIN: f64 = 1e-7;

pub fn moved(c: &Cylinder, motion: &RigidTransform) -> Cylinder {
    let moved = c.moved(motion).unwrap();
    *moved.as_any().downcast_ref().unwrap()
}

#[test]
fn random_parallel_pairs_keep_their_lines_when_swapped_and_when_moved() {
    let mut rng = Rng::new(1401);
    for case in 0..300 {
        let radius = 10.0_f64.powf(rng.between(-2.0, 4.0));
        // The angles at which a point of both circles is seen from each
        // centre, the second centre along x: the rest follows.
        let one = rng.between(0.2, PI - 0.5);
        let two = rng.between(one + 0.3, PI - 0.2);
        let (mut other, mut apart) = (
            radius * one.sin() / two.sin(),
            radius * (two - one).sin() / two.sin(),
        );
        let mut at = [radius * one.cos(), radius * one.sin()];
        let lines = match case % 4 {
            0 => 2,
            // Touching outside, and inside either way.
            1 => {
                (other, apart, at) = (radius * 0.6, radius * 1.6, [radius, 0.0]);
                1
            }
            2 => {
                let larger = case % 8 == 2;
                let share = if larger { 1.7 } else { 0.4 };
                other = radius * share;
                apart = radius * (share - 1.0).abs();
                at = [if larger { -radius } else { radius }, 0.0];
                1
            }
            // Apart, or one inside the other.
            _ => {
                let inside = case % 8 == 3;
                other = radius * 0.5;
                apart = radius * if inside { 0.3 } else { 1.6 } + 0.01;
                if inside {
                    other = apart + radius * 1.5;
                }
                0
            }
        };
        let contact = if lines == 2 {
            Contact::Transversal
        } else {
            Contact::Tangent
        };
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let a = cylinder(f, radius, ParameterRange::FULL_TURN, (-40.0, 60.0));
        // The second may run against the first.
        let turned = if case % 3 == 0 { -1.0 } else { 1.0 };
        let f = frame([apart, 0.0, 0.0], [0.0, 0.0, turned], [0.0, 1.0, 0.0]);
        let height = if turned > 0.0 {
            (-20.0, 80.0)
        } else {
            (-80.0, 20.0)
        };
        let b = cylinder(f, other, ParameterRange::FULL_TURN, height);
        let motion = rng.motion();
        let expected: Vec<[Point3; 2]> = [1.0, -1.0]
            .iter()
            .take(lines)
            .map(|side| {
                [-20.0, 60.0].map(|z| {
                    motion
                        .apply_point(Point3::new(at[0], side * at[1], z))
                        .unwrap()
                })
            })
            .collect();
        let (a, b) = (moved(&a, &motion), moved(&b, &motion));
        let result = solve(&a, &b, tol());
        assert_same_ends(&all_ends(&result), &expected, tol().linear());
        for curve in result.curves() {
            assert_eq!(curve.contact, contact, "{case}");
            assert!(curve.error <= tol().linear(), "{case}: {}", curve.error);
        }
        let swapped = solve(&b, &a, tol());
        assert_same_ends(&all_ends(&swapped), &all_ends(&result), 1e-12);
        check_intersection(&a, &b, &result, tol(), &CheckOptions::default());
    }
}

/// How far inside the patch `p` is, under 0 outside it.
fn inside(round: &Cylinder, p: Point3) -> f64 {
    let f = round.frame();
    let offset = p - f.origin();
    let angle = offset.dot(f.y_axis()).atan2(offset.dot(f.x_axis()));
    let turn = round.u_domain();
    let around = if turn.length() >= TAU {
        f64::INFINITY
    } else {
        let past = (angle - turn.start()).rem_euclid(TAU);
        // Past the end by less than back to the start is past the end.
        let angle = if past - turn.length() < TAU - past {
            past
        } else {
            past - TAU
        };
        angle.min(turn.length() - angle) * round.radius()
    };
    let v = offset.dot(f.z_axis());
    let heights = round.v_domain();
    around.min(v - heights.start()).min(heights.end() - v)
}

/// How far `p` is from the two carriers, whichever is more.
fn off(a: &Cylinder, b: &Cylinder, p: Point3) -> f64 {
    let from = |c: &Cylinder| {
        let f = c.frame();
        let offset = p - f.origin();
        (offset.dot(f.x_axis()).hypot(offset.dot(f.y_axis())) - c.radius()).abs()
    };
    from(a).max(from(b))
}

/// The points at which the ruling of `a` at `u` meets `b`, both of one radius
/// with axes through `centre`.
fn met_at(a: &Cylinder, b: &Cylinder, centre: Point3, u: f64) -> [Point3; 2] {
    let (f, other) = (a.frame(), b.frame().z_axis());
    let axis = f.z_axis();
    let radial: Vector3 = (f.x_axis() * u.cos() + f.y_axis() * u.sin()) * a.radius();
    let lean = axis.dot(other);
    let sine = axis.cross(other).length();
    [1.0, -1.0].map(|side| {
        let v = radial.dot(other) * (lean + side) / (sine * sine);
        centre + radial + axis * v
    })
}

/// Every point of the two ellipses that is inside both patches is in the
/// result, every point of the result is on both surfaces and inside both
/// patches, and a crossing inside both is marked.
fn expect_the_ellipses(
    a: &Cylinder,
    b: &Cylinder,
    centre: Point3,
    result: &SurfaceIntersection,
    case: usize,
) {
    let turn = a.u_domain();
    for i in 0..=360 {
        let u = turn.start() + turn.length() * f64::from(i) / 360.0;
        for p in met_at(a, b, centre, u) {
            if inside(a, p).min(inside(b, p)) > MARGIN {
                let distance = distance_to(result, p);
                assert!(distance < tol().linear(), "{case} {u}: {distance}");
            }
        }
    }
    for curve in result.curves() {
        assert!(curve.error <= tol().linear(), "{case}: {}", curve.error);
        let domain = curve.curve.domain();
        for i in 0..=32 {
            let t = domain.start() + domain.length() * f64::from(i) / 32.0;
            let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
            assert!(off(a, b, p) < tol().linear(), "{case}: {p:?}");
            assert!(inside(a, p).min(inside(b, p)) > -MARGIN, "{case}: {p:?}");
        }
    }
    let side = a.frame().z_axis().cross(b.frame().z_axis());
    let side = side.normalized().unwrap() * a.radius();
    for crossing in [centre + side, centre - side] {
        if inside(a, crossing).min(inside(b, crossing)) > MARGIN {
            let found = result
                .points()
                .iter()
                .find(|q| (q.point - crossing).length() < 1e-8);
            let found = found.unwrap_or_else(|| panic!("{case}: {result:?}"));
            assert_eq!(found.on_curves.len(), 2, "{case}");
        }
    }
}

/// Two cylinders of one radius whose axes meet at the origin, whose heights
/// and turns each cut the ellipses across or leave them be.
fn meeting(rng: &mut Rng, case: usize) -> (Cylinder, Cylinder) {
    let radius = 10.0_f64.powf(rng.between(-2.0, 2.0));
    let angle = rng.between(0.3, PI - 0.3);
    let (sin, cos) = angle.sin_cos();
    let reach = radius * (1.0 / (angle / 2.0).tan()).max((angle / 2.0).tan());
    let turn = |rng: &mut Rng, whole: bool| {
        if whole {
            ParameterRange::FULL_TURN
        } else {
            let from = rng.between(-PI, PI);
            range(from, from + rng.between(1.0, 6.0))
        }
    };
    let heights = |which: usize| {
        let (low, high) = [(2.0, 2.0), (0.5, 0.8), (1.3, 0.3), (0.8, 2.0)][which % 4];
        (-low * reach, high * reach)
    };
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = cylinder(f, radius, turn(rng, case.is_multiple_of(3)), heights(case));
    let f = frame([0.0; 3], [sin, 0.0, cos], [cos, 0.0, -sin]);
    let whole = !case.is_multiple_of(2);
    let b = cylinder(f, radius, turn(rng, whole), heights(case / 4));
    (a, b)
}

#[test]
fn random_meeting_pairs_keep_their_ellipses_when_swapped_and_when_moved() {
    let mut rng = Rng::new(1402);
    let origin = Point3::new(0.0, 0.0, 0.0);
    for case in 0..80 {
        let (a, b) = meeting(&mut rng, case);
        let result = solve(&a, &b, tol());
        expect_the_ellipses(&a, &b, origin, &result, case);

        let swapped = solve(&b, &a, tol());
        assert_same_ends(&all_ends(&swapped), &all_ends(&result), 1e-12);
        assert_eq!(swapped.points().len(), result.points().len(), "{case}");

        let motion = rng.motion();
        let (a, b) = (moved(&a, &motion), moved(&b, &motion));
        let found = solve(&a, &b, tol());
        let centre = motion.apply_point(origin).unwrap();
        expect_the_ellipses(&a, &b, centre, &found, case);
        assert_eq!(found.curves().len(), result.curves().len(), "{case}");
        assert_eq!(found.points().len(), result.points().len(), "{case}");
        let open = |r: &SurfaceIntersection| -> Vec<[Point3; 2]> {
            let curves = r.curves().iter().filter(|c| !c.closed);
            curves.map(ends).collect()
        };
        let shift = |p: Point3| motion.apply_point(p).unwrap();
        let expected: Vec<[Point3; 2]> = open(&result).iter().map(|e| e.map(shift)).collect();
        assert_same_ends(&open(&found), &expected, tol().linear());
        if case.is_multiple_of(8) {
            let options = CheckOptions::default().with_samples(4000);
            check_intersection(&a, &b, &found, tol(), &options);
        }
    }
}
