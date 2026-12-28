//! Random leaning planes and cylinders, up to 10 m from the origin, radii of
//! 1e-2 to 1e4 mm. The oracle solves, at each angle of the cylinder, for the
//! height where the ruling there meets the plane.

use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::support::{CheckOptions, check_intersection};
use crate::surface_common::{Rng, all_ends, assert_same_ends, solve};
use crate::surface_plane_cylinder_conics::distance_to;
use geometry::{Cylinder, ParameterRange, Plane, Point3, RigidTransform, Surface};
use rcad_intersect::SurfaceIntersection;
use std::f64::consts::{PI, TAU};

/// How far past a bound a point may be, or must be short of one for the
/// oracle to ask for it, in millimetres.
const MARGIN: f64 = 1e-7;

/// How far inside both patches `p` is: under 0 if it is outside either.
fn inside(flat: &Plane, round: &Cylinder, p: Point3) -> f64 {
    let room = |x: f64, d: ParameterRange| (x - d.start()).min(d.end() - x);
    let f = flat.frame();
    let offset = p - f.origin();
    let on_flat = room(offset.dot(f.x_axis()), flat.u_domain())
        .min(room(offset.dot(f.y_axis()), flat.v_domain()));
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
    on_flat
        .min(around)
        .min(room(offset.dot(f.z_axis()), round.v_domain()))
}

/// How far `p` is from the plane or from the cylinder, whichever is more.
fn off(flat: &Plane, round: &Cylinder, p: Point3) -> f64 {
    let f = flat.frame();
    let height = (p - f.origin()).dot(f.z_axis()).abs();
    let f = round.frame();
    let offset = p - f.origin();
    let radius = offset.dot(f.x_axis()).hypot(offset.dot(f.y_axis()));
    height.max((radius - round.radius()).abs())
}

/// The point of the ruling of `round` at the angle `u` that is on the plane.
fn met_at(flat: &Plane, round: &Cylinder, u: f64) -> Point3 {
    let (f, normal) = (round.frame(), flat.frame().z_axis());
    let foot = f.origin() + (f.x_axis() * u.cos() + f.y_axis() * u.sin()) * round.radius();
    let v = (flat.frame().origin() - foot).dot(normal) / f.z_axis().dot(normal);
    foot + f.z_axis() * v
}

/// Every point of the cut that is inside both patches is in the result, and
/// every point of the result is on both surfaces and inside both patches.
fn expect_the_cut(flat: &Plane, round: &Cylinder, result: &SurfaceIntersection, case: usize) {
    let turn = round.u_domain();
    for i in 0..=360 {
        let u = turn.start() + turn.length() * f64::from(i) / 360.0;
        let p = met_at(flat, round, u);
        if inside(flat, round, p) > MARGIN {
            let distance = distance_to(result, p);
            assert!(
                distance < tol().linear(),
                "{case} {u}: {distance} {result:?}"
            );
        }
    }
    for curve in result.curves() {
        assert!(curve.error <= tol().linear(), "{case}: {}", curve.error);
        let domain = curve.curve.domain();
        for i in 0..=32 {
            let t = domain.start() + domain.length() * f64::from(i) / 32.0;
            let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
            assert!(off(flat, round, p) < tol().linear(), "{case}: {p:?}");
            assert!(inside(flat, round, p) > -MARGIN, "{case}: {p:?}");
        }
    }
    for point in result.points() {
        assert!(off(flat, round, point.point) < tol().linear(), "{case}");
    }
}

/// A cylinder about the z axis and a plane that leans to it, whose heights,
/// turn and patch each cut the conic across or leave it be.
fn placed(rng: &mut Rng, case: usize) -> (Plane, Cylinder) {
    let radius = 10.0_f64.powf(rng.between(-2.0, 4.0));
    // Steep ellipses on large cylinders take thousands of knots to fit.
    let steepest = if radius > 100.0 { 0.4 } else { 1.3 };
    let angle = rng.between(0.02, steepest) * if case.is_multiple_of(2) { 1.0 } else { -1.0 };
    let (sin, cos) = angle.sin_cos();
    // How far the cut goes above and below its middle.
    let rise = radius * angle.abs().tan();
    let heights = [(2.0, 2.0), (0.5, 0.8), (1.3, 0.3), (0.8, 2.0)][case / 2 % 4];
    let turn = if case.is_multiple_of(3) {
        ParameterRange::FULL_TURN
    } else {
        let from = rng.between(-PI, PI);
        range(from, from + rng.between(0.5, 6.0))
    };
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let height = (-heights.0 * rise, heights.1 * rise);
    let round = cylinder(f, radius, turn, height);
    let wide = 4.0 * radius;
    let low = if case % 5 < 2 {
        rng.between(-0.6, 0.6) * radius
    } else {
        -wide
    };
    // The same plane, facing with the axis or against it.
    let side = if case % 16 < 8 { 1.0 } else { -1.0 };
    let normal = [side * sin, 0.0, side * cos];
    let f = frame([0.0; 3], normal, [cos, 0.0, -sin]);
    (plane(f, (low, wide), (-wide, wide)), round)
}

#[test]
fn random_leaning_planes_agree_with_the_rulings_when_swapped_and_when_moved() {
    let mut rng = Rng::new(1325);
    for case in 0..120 {
        let (flat, round) = placed(&mut rng, case);
        let result = solve(&flat, &round, tol());
        expect_the_cut(&flat, &round, &result, case);

        let swapped = solve(&round, &flat, tol());
        assert_same_ends(&all_ends(&swapped), &all_ends(&result), 1e-12);
        assert_eq!(swapped.points().len(), result.points().len(), "{case}");
        for (a, b) in result.curves().iter().zip(swapped.curves()) {
            let domain = a.curve.domain();
            let middle = domain.start() + domain.length() / 2.0;
            let [one, two] = [&a.pcurve_first, &b.pcurve_second];
            assert_eq!(one.evaluate(middle).unwrap(), two.evaluate(middle).unwrap());
        }

        let motion = rng.motion();
        expect_moved(&flat, &round, &result, &motion, case);
        if case.is_multiple_of(8) {
            check_closely(&flat, &round);
            check_closely(&round, &flat);
        }
    }
}

/// The checker's own samples are too few here: at 400 the chords between
/// them leave a circle of 10 m radius by more than its reach.
fn check_closely(first: &dyn Surface, second: &dyn Surface) {
    let result = solve(first, second, tol());
    let options = CheckOptions::default().with_samples(4000);
    check_intersection(first, second, &result, tol(), &options);
}

/// Both surfaces moved give the moved result.
fn expect_moved(
    flat: &Plane,
    round: &Cylinder,
    result: &SurfaceIntersection,
    motion: &RigidTransform,
    case: usize,
) {
    let (flat, round) = (flat.moved(motion).unwrap(), round.moved(motion).unwrap());
    let flat: &Plane = flat.as_any().downcast_ref().unwrap();
    let round: &Cylinder = round.as_any().downcast_ref().unwrap();
    let moved = solve(flat, round, tol());
    expect_the_cut(flat, round, &moved, case);
    assert_eq!(moved.curves().len(), result.curves().len(), "{case}");
    assert_eq!(moved.points().len(), result.points().len(), "{case}");
    let shift = |p: Point3| motion.apply_point(p).unwrap();
    let open = |r: &SurfaceIntersection| -> Vec<[Point3; 2]> {
        let curves = r.curves().iter().filter(|c| !c.closed);
        curves.map(crate::surface_common::ends).collect()
    };
    let expected: Vec<[Point3; 2]> = open(result).iter().map(|e| e.map(shift)).collect();
    assert_same_ends(&open(&moved), &expected, tol().linear());
}
