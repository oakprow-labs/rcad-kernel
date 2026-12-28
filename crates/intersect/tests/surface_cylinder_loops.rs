//! Two cylinders where only some rulings of one meet the other: one closed
//! curve. The oracles are the quadratic in the height along each ruling of
//! either cylinder, the square root for axes at right angles, and a count of
//! the curves from which rulings meet the other cylinder.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, range, tol};
use crate::support::{CheckOptions, check_intersection};
use crate::surface_common::{Rng, checked, ends, solve};
use crate::surface_cylinder_branches::{
    expect_on_both, expect_same_curves, inside, on_ruling, slanted,
};
use crate::surface_cylinder_sweeps::moved;
use crate::surface_cylinders::{FULL, both_ways, upright};
use crate::surface_plane_cylinder_conics::distance_to;
use geometry::{Cylinder, GeometryError, Point3, RigidTransform};
use rcad_intersect::{Contact, IntersectError, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, TAU};

/// How far each point is from the result, from samples of each curve and about
/// the nearest of them. They are close enough together that this is not the
/// other side of a loop that nearly meets itself.
fn off_the_result(result: &SurfaceIntersection, points: &[Point3]) -> Vec<f64> {
    let alone = |p: Point3| result.points().iter().map(move |q| (q.point - p).length());
    let least = points
        .iter()
        .map(|&p| alone(p).fold(f64::INFINITY, f64::min));
    let mut least: Vec<f64> = least.collect();
    for curve in result.curves() {
        let domain = curve.curve.domain();
        let held = |t: f64| t.clamp(domain.start(), domain.end());
        let at = |t: f64| curve.curve.evaluate(held(t)).unwrap();
        let width = domain.length() / 2048.0;
        let samples = (0..=2048).map(|i| domain.start() + width * f64::from(i));
        let samples: Vec<(f64, Point3)> = samples.map(|t| (t, at(t))).collect();
        for (&p, least) in points.iter().zip(&mut least) {
            let off = |q: Point3| (q - p).length();
            let nearest = samples.iter().min_by(|a, b| off(a.1).total_cmp(&off(b.1)));
            let mut best = nearest.unwrap().0;
            let mut step = width;
            for _ in 0..40 {
                let around = [best - step, best, best + step];
                let nearer = |a: &f64, b: &f64| off(at(*a)).total_cmp(&off(at(*b)));
                best = around.into_iter().min_by(nearer).unwrap();
                step /= 2.0;
            }
            *least = least.min(off(at(best)));
        }
    }
    least
}

/// Every point of the rulings of either cylinder that is on the other and
/// inside both patches is within `within` of the result.
fn expect_all_rulings(a: &Cylinder, b: &Cylinder, result: &SurfaceIntersection, within: f64) {
    let mut exact = Vec::new();
    for (one, other) in both_ways(a, b) {
        let rulings = (0..90).map(|i| TAU * f64::from(i) / 90.0 + 0.01);
        exact.extend(rulings.filter_map(|u| on_ruling(one, other, u)).flatten());
    }
    exact.retain(|&p| inside(a, p, 1e-6) && inside(b, p, 1e-6));
    for (p, off) in exact.iter().zip(off_the_result(result, &exact)) {
        assert!(off < within, "{p:?} is {off} from the result");
    }
}

/// How many closed curves two whole cylinders meet in, from which rulings of
/// `one` meet `other`: each unbroken run of them holds one, and if all do there
/// are two. The rulings are close together about the four where a run can start
/// or end when the axes pass along x and y, down to `least` radians from them.
fn count_of_curves(one: &Cylinder, other: &Cylinder, least: f64) -> usize {
    let mut angles: Vec<f64> = (0..720).map(|i| TAU * f64::from(i) / 720.0).collect();
    for quarter in 0..4 {
        let at = f64::from(quarter) * FRAC_PI_2;
        let mut step = 0.01;
        while step > least {
            angles.extend([at - step, at + step].map(|u| u.rem_euclid(TAU)));
            step /= 1.5;
        }
    }
    angles.sort_by(f64::total_cmp);
    let met: Vec<bool> = angles
        .iter()
        .map(|&u| on_ruling(one, other, u).is_some())
        .collect();
    if !met.contains(&false) {
        return 2;
    }
    let before = |i: usize| met[(i + met.len() - 1) % met.len()];
    (0..met.len()).filter(|&i| met[i] && !before(i)).count()
}

/// The result is one closed curve of crossing surfaces and nothing else.
fn expect_one_loop(result: &SurfaceIntersection) {
    assert_eq!(result.curves().len(), 1, "{result:?}");
    assert!(result.points().is_empty(), "{result:?}");
    let curve = &result.curves()[0];
    assert!(curve.closed, "{result:?}");
    assert_eq!(curve.contact, Contact::Transversal);
    let [start, end] = ends(curve);
    assert_eq!(start, end);
}

/// `c` with its origin, and so its patch, `by` along its axis.
fn slid(c: &Cylinder, by: f64) -> Cylinder {
    let along = c.frame().z_axis() * by;
    let by = frame(
        [along.x, along.y, along.z],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    );
    moved(c, &RigidTransform::new(by))
}

/// Where the refused pair touches.
fn touch(result: Result<SurfaceIntersection, IntersectError>) -> Point3 {
    match result {
        Err(IntersectError::SingularIntersection { point, .. }) => point,
        other => panic!("{other:?}"),
    }
}

#[test]
fn axes_at_right_angles_that_pass_meet_in_the_loop_of_the_square_root() {
    // The wider lies along x, `apart` along y: a point of the thinner at angle
    // `t` meets it at the heights `±sqrt(s^2 - (r sin t - apart)^2)`, if at all.
    for (radius, other, apart) in [
        (1.0, 2.0, 1.5),
        (1.0, 2.0, -2.9),
        (2.0, 2.0, 1.0),
        (3.0, 3.5, 0.6),
        (1.0, 50.0, 49.5),
    ] {
        let a = upright(0.0, 0.0, radius, FULL, (-60.0, 60.0));
        let b = slanted(other, FRAC_PI_2, apart, 60.0);
        let results = both_ways(&a, &b).map(|(first, second)| checked(first, second));
        expect_same_curves(&results[0], &results[1]);
        for result in &results {
            expect_one_loop(result);
            expect_on_both(&a, &b, result);
            let mut met = 0;
            for i in 0..180 {
                let t = TAU * f64::from(i) / 180.0 + 0.01;
                let square = other * other - (radius * t.sin() - apart).powi(2);
                if square < 0.0 {
                    continue;
                }
                met += 1;
                for z in [square.sqrt(), -square.sqrt()] {
                    let p = Point3::new(radius * t.cos(), radius * t.sin(), z);
                    let off = distance_to(result, p);
                    assert!(off < tol().linear(), "{radius} {t}: {off}");
                }
            }
            assert!(met > 20 && met < 180, "{met}");
        }
    }
}

#[test]
fn skew_axes_at_any_angle_meet_in_one_loop_on_the_rulings_of_either() {
    for (radius, other, angle, apart) in [
        (1.0, 3.0, FRAC_PI_3, 2.5),
        (2.0, 2.5, 1.2, 4.0),
        (1.0, 3.0, 0.3, -2.5),
        (2.0, 3.6, 0.05, 2.4),
        (2.0, 2.0, 1.0, 0.1),
        (0.01, 0.05, 2.0, 0.045),
    ] {
        let reach = 3.0 * (radius + other) / f64::sin(angle);
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        assert_eq!(count_of_curves(&a, &b, 1e-9), 1);
        assert_eq!(count_of_curves(&b, &a, 1e-9), 1);
        let result = solve(&a, &b, tol());
        expect_one_loop(&result);
        expect_on_both(&a, &b, &result);
        expect_all_rulings(&a, &b, &result, tol().linear());
        if radius < 2.0 {
            expect_same_curves(&result, &solve(&b, &a, tol()));
        }
    }
}

#[test]
fn the_farthest_ruling_makes_two_curves_a_touch_or_one_by_the_tolerance() {
    // The farthest ruling of the thinner is `past` outside the wider: two
    // curves at the tolerance or more inside (`<=`), one at the tolerance or
    // more outside (`>=`), and between them the two are not told from a curve
    // that crosses itself.
    let step = BINARY / 1024.0;
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    for (past, curves) in [
        (-BINARY - step, Some(2)),
        (-BINARY, Some(2)),
        (-BINARY + step, None),
        (-step, None),
        (0.0, None),
        (step, None),
        (BINARY - step, None),
        (BINARY, Some(1)),
        (BINARY + step, Some(1)),
    ] {
        for side in [1.0, -1.0] {
            let b = slanted(2.0, FRAC_PI_2, side * (1.0 + past), 10.0);
            for (first, second) in both_ways(&a, &b) {
                let result = intersect_surfaces(first, second, binary_tol());
                if let Some(curves) = curves {
                    let result = result.unwrap();
                    assert_eq!(result.curves().len(), curves, "{past}: {result:?}");
                    assert_eq!(count_of_curves(&a, &b, 1e-9), curves);
                    let options = CheckOptions::default();
                    check_intersection(first, second, &result, binary_tol(), &options);
                    expect_all_rulings(&a, &b, &result, 2.0 * BINARY);
                } else {
                    // Halfway between the two surfaces, on the line square to
                    // both axes.
                    let at = Point3::new(0.0, side * (past / 2.0 - 1.0), 0.0);
                    assert!((touch(result) - at).length() < 1e-14, "{past}");
                }
            }
        }
    }
}

#[test]
fn the_nearest_ruling_makes_one_curve_a_touch_or_none_by_the_tolerance() {
    let step = BINARY / 1024.0;
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    for (gap, curves) in [
        (-BINARY - step, Some(1)),
        (-BINARY, Some(1)),
        (-BINARY + step, None),
        (0.0, None),
        (BINARY - step, None),
        (BINARY, Some(0)),
        (BINARY + step, Some(0)),
    ] {
        for side in [1.0, -1.0] {
            let b = slanted(2.0, FRAC_PI_2, side * (3.0 + gap), 10.0);
            for (first, second) in both_ways(&a, &b) {
                let result = intersect_surfaces(first, second, binary_tol());
                if let Some(curves) = curves {
                    let result = result.unwrap();
                    assert_eq!(result.curves().len(), curves, "{gap}: {result:?}");
                    assert_eq!(count_of_curves(&a, &b, 1e-9), curves);
                    if curves > 0 {
                        let options = CheckOptions::default();
                        check_intersection(first, second, &result, binary_tol(), &options);
                    }
                    expect_all_rulings(&a, &b, &result, BINARY);
                } else {
                    let at = Point3::new(0.0, side * (1.0 + gap / 2.0), 0.0);
                    assert!((touch(result) - at).length() < 1e-14, "{gap}");
                }
            }
        }
    }
}

#[test]
fn a_touch_is_on_both_surfaces_wherever_the_pair_is() {
    let mut rng = Rng::new(1515);
    for case in 0..40 {
        let radius = 10.0_f64.powf(rng.between(-1.0, 2.0));
        let other = radius * rng.between(1.05, 4.0);
        let angle = rng.between(0.2, PI - 0.2);
        let short = rng.between(-0.9, 0.9) * tol().linear();
        let nearest = if case % 2 == 0 {
            other - radius
        } else {
            other + radius
        };
        let reach = 3.0 * (radius + other) / angle.sin();
        // Each origin anywhere along its own axis, so that the touch is not
        // beside either.
        let [one, two] = [(); 2].map(|()| rng.between(-0.3, 0.3) * reach);
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let a = slid(&a, one);
        let b = slid(&slanted(other, angle, nearest + short, reach), two);
        let motion = rng.motion();
        let at = [(a, b), (moved(&a, &motion), moved(&b, &motion))].map(|(p, q)| {
            let found = both_ways(&p, &q).map(|(x, y)| touch(intersect_surfaces(x, y, tol())));
            assert_eq!(found[0], found[1]);
            for c in [&p, &q] {
                let d = found[0] - c.frame().origin();
                let off = d.cross(c.frame().z_axis()).length() - c.radius();
                assert!(off.abs() <= short.abs() / 2.0 + 1e-10, "{case}: {off}");
            }
            found[0]
        });
        let still = motion.apply_point(at[0]).unwrap();
        assert!((at[1] - still).length() < 1e-9, "{case}");
    }
}

#[test]
fn a_pair_is_not_decided_nearer_to_a_touch_than_the_distance_rounds_by() {
    // Along axes 1e-4 radians apart, `64 eps` times the reach of the patches is
    // over 8 tolerances once it is over the sine. The patches are so far along
    // the axes that the curves do not come to them.
    let (angle, reach) = (1e-4_f64, 3e5);
    let a = upright(0.0, 0.0, 10.0, FULL, (reach - 1.0, reach));
    let doubt = 64.0 * f64::EPSILON * (2.0 * reach + 60.0) / angle.sin();
    assert!(doubt > 8.0 * tol().linear(), "{doubt}");
    for nearest in [10.0, 30.0] {
        for (share, decided) in [
            (-1.01, true),
            (-0.99, false),
            (0.0, false),
            (0.99, false),
            (1.01, true),
        ] {
            for side in [1.0, -1.0] {
                let apart = side * (nearest + share * doubt);
                let b = slanted(20.0, angle, apart, reach);
                let b = cylinder(*b.frame(), 20.0, FULL, (reach - 1.0, reach));
                for (first, second) in both_ways(&a, &b) {
                    let result = intersect_surfaces(first, second, tol());
                    if decided {
                        assert!(result.unwrap().is_empty(), "{nearest} {share}");
                    } else {
                        touch(result);
                    }
                }
            }
        }
    }
}

#[test]
fn random_pairs_have_the_curves_that_the_rulings_count() {
    let mut rng = Rng::new(1516);
    let mut seen = [0; 3];
    for case in 0..20 {
        let radius = 10.0_f64.powf(rng.between(-1.0, 0.5));
        let other = radius * rng.between(1.0, 3.0);
        let angle = rng.between(0.3, PI - 0.3);
        // Some tolerances to either side of a touch, or anywhere.
        let beside = 10.0_f64.powf(rng.between(0.1, 3.0)) * tol().linear();
        let apart = match case % 5 {
            0 => other - radius - beside,
            1 => other - radius + beside,
            2 => other + radius - beside,
            3 => other + radius + beside,
            _ => rng.between(0.0, other + radius),
        };
        let apart = if case % 2 == 0 { apart } else { -apart };
        let reach = 3.0 * (radius + other) / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        let result = solve(&a, &b, tol());
        let counts = [(&a, &b), (&b, &a)].map(|(p, q)| count_of_curves(p, q, 1e-9));
        assert_eq!(counts, [result.curves().len(); 2], "{case}: {result:?}");
        assert!(result.points().is_empty(), "{case}: {result:?}");
        seen[counts[0]] += 1;
        expect_on_both(&a, &b, &result);
    }
    assert!(seen.iter().all(|&n| n > 2), "{seen:?}");
}

#[test]
fn a_loop_that_barely_misses_being_two_stays_near_the_exact_one() {
    // It turns back `2 sqrt(2 r g)` short of itself round the thinner, with `g`
    // how far the farthest ruling is outside the wider.
    for (radius, other, angle) in [
        (1.0, 2.0, FRAC_PI_2),
        (2.0, 2.0, 1.0),
        (3.0, 3.001, FRAC_PI_2),
        (2.0, 3.0, 0.6),
    ] {
        let reach = 3.0 * (radius + other) / f64::sin(angle);
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, other - radius + 1.5 * tol().linear(), reach);
        let result = solve(&a, &b, tol());
        expect_one_loop(&result);
        expect_on_both(&a, &b, &result);
        let beside = (-40..=40).map(|i| (f64::from(i) / 40.0).powi(3) * PI);
        let rulings = beside.filter_map(|by| on_ruling(&a, &b, 3.0 * FRAC_PI_2 + by));
        let exact: Vec<Point3> = rulings.flatten().collect();
        assert!(exact.len() > 100, "{}", exact.len());
        for off in off_the_result(&result, &exact) {
            assert!(off < tol().linear(), "{radius}: {off}");
        }
    }
}

#[test]
fn a_thin_cylinder_that_barely_dips_in_has_a_small_loop() {
    let t = tol().linear();
    for (radius, other) in [(2.0 * t, 2.0 * t), (5.0 * t, 1.0), (1.0, 1.0), (1.0, 1e3)] {
        let depth = 1.5 * t;
        let reach = 3.0 * (radius + other);
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, FRAC_PI_2, radius + other - depth, reach);
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            expect_one_loop(&result);
            expect_on_both(&a, &b, &result);
            // It reaches to where the rulings leave the wider.
            let sin = (radius - depth) / radius;
            let p = Point3::new(radius * (1.0 - sin * sin).sqrt(), radius * sin, 0.0);
            assert!(distance_to(&result, p) < t, "{radius} {other}");
        }
    }
}

#[test]
fn a_loop_is_cut_to_both_turns_and_heights() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let part = |turn, height| cylinder(f, 1.0, turn, height);
    let base = slanted(2.0, FRAC_PI_3, 1.75, 20.0);
    let g = *base.frame();
    let whole = part(FULL, (-10.0, 10.0));
    let cases = [
        // Across the seam of the thinner, and about the ruling farthest out.
        (part(range(-1.0, 1.5), (-10.0, 10.0)), base),
        (part(range(2.0, 6.0), (-10.0, 10.0)), base),
        (part(FULL, (0.5, 1.5)), base),
        (part(FULL, (-0.2, 0.3)), base),
        (whole, cylinder(g, 2.0, range(-1.5, 0.1), (-20.0, 20.0))),
        (whole, cylinder(g, 2.0, FULL, (-0.25, 0.5))),
        (
            part(range(0.5, 4.0), (-1.0, 1.5)),
            cylinder(g, 2.0, range(-2.0, 2.0), (-1.0, 2.0)),
        ),
    ];
    for (case, (a, b)) in cases.into_iter().enumerate() {
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert!(!result.curves().is_empty(), "{case}: {result:?}");
            assert!(result.curves().iter().all(|c| !c.closed), "{result:?}");
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, tol().linear());
            for curve in result.curves() {
                let domain = curve.curve.domain();
                for i in 0..=200 {
                    let t = domain.start() + domain.length() * f64::from(i) / 200.0;
                    let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
                    assert!(inside(&a, p, -1e-5) && inside(&b, p, -1e-5), "{t}: {p:?}");
                }
            }
        }
    }
}

#[test]
fn random_patches_hold_the_parts_of_a_loop_that_are_inside_both() {
    let mut rng = Rng::new(1518);
    let mut arcs = 0;
    for case in 0..60 {
        let radius = 10.0_f64.powf(rng.between(-1.0, 1.0));
        let other = radius * rng.between(1.0, 3.0);
        let angle = rng.between(0.3, PI - 0.3);
        let apart = rng.between(other - radius, other + radius);
        let whole = [
            upright(0.0, 0.0, radius, FULL, (-1.0, 1.0)),
            slanted(other, angle, apart, 1.0),
        ];
        let motion = rng.motion();
        let [a, b] = whole.map(|c| {
            let from = rng.between(-PI, PI);
            let turn = range(from, from + rng.between(2.0, TAU));
            let reach = [(); 2].map(|()| rng.between(0.1, 2.5) * other);
            let part = cylinder(*c.frame(), c.radius(), turn, (-reach[0], reach[1]));
            moved(&part, &motion)
        });
        let result = solve(&a, &b, tol());
        check_intersection(&a, &b, &result, tol(), &CheckOptions::default());
        expect_same_curves(&result, &solve(&b, &a, tol()));
        expect_all_rulings(&a, &b, &result, tol().linear());
        for curve in result.curves() {
            let domain = curve.curve.domain();
            for i in 0..=100 {
                let t = domain.start() + domain.length() * f64::from(i) / 100.0;
                let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
                assert!(
                    inside(&a, p, -1e-4) && inside(&b, p, -1e-4),
                    "{case}: {p:?}"
                );
            }
        }
        arcs += result.curves().iter().filter(|c| !c.closed).count();
    }
    assert!(arcs > 40, "{arcs}");
}

#[test]
fn an_end_through_a_turning_point_cuts_the_loop_there() {
    // At right angles the turning points are at the height 0 of the thinner, on
    // the ruling of the wider that is nearest to the thinner's axis. There an
    // angle on the thinner off by its last bit is 1e-8 radians along the loop.
    let (radius, other, apart) = (100.0, 150.0, 120.0);
    let up = upright(0.0, 0.0, radius, FULL, (-400.0, 400.0));
    let across = slanted(other, FRAC_PI_2, apart, 400.0);
    let sin: f64 = (apart - other) / radius;
    let turning = [1.0, -1.0].map(|k| {
        let x = k * radius * (1.0 - sin * sin).sqrt();
        Point3::new(x, radius * sin, 0.0)
    });
    let cut_a = cylinder(*up.frame(), radius, FULL, (0.0, 400.0));
    // The wider's angle is measured from `-z` towards y.
    let nearest = cylinder(
        *across.frame(),
        other,
        range(-FRAC_PI_2, FRAC_PI_2),
        (-400.0, 400.0),
    );
    for (a, b) in [(cut_a, across), (up, nearest)] {
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert_eq!(result.curves().len(), 1, "{result:?}");
            assert!(result.points().is_empty(), "{result:?}");
            assert!(!result.curves()[0].closed);
            expect_on_both(&a, &b, &result);
            let found = ends(&result.curves()[0]);
            for p in turning {
                let near = found.map(|q| (q - p).length());
                assert!(near[0].min(near[1]) < 1e-10, "{p:?}: {found:?}");
            }
        }
    }
}

#[test]
fn an_end_just_beside_a_turning_point_cuts_the_loop_at_the_end() {
    // The rim is so near that an angle on the thinner off by its last bit moves
    // the place found from it by as much as the rim is off that point.
    let (radius, other) = (100.0, 150.0);
    let b = slanted(other, FRAC_PI_2, 120.0, 400.0);
    for rim in [3e-7, 1e-5] {
        for rim in [rim, -rim] {
            let a = upright(0.0, 0.0, radius, FULL, (rim, 400.0));
            let result = solve(&a, &b, tol());
            assert_eq!(result.curves().len(), 1, "{result:?}");
            for p in ends(&result.curves()[0]) {
                assert!((p.z - rim).abs() < 1e-10, "{rim}: {p:?}");
            }
        }
    }
}

#[test]
fn an_end_that_a_loop_only_grazes_keeps_it_whole_or_holds_a_point() {
    // At right angles the loop reaches from `-c` to `c` along the wider, at its
    // turning points, and from `-h` to `h` up the thinner.
    let (radius, other, apart) = (1.0_f64, 2.0_f64, 2.5);
    let sin = (apart - other) / radius;
    let c = (1.0 - sin * sin).sqrt() * radius;
    let h = (other * other - (apart - radius) * (apart - radius)).sqrt();
    let (up, across) = (
        upright(0.0, 0.0, radius, FULL, (-10.0, 10.0)),
        slanted(other, FRAC_PI_2, apart, 10.0),
    );
    // `under` is how far inside its end the end of the patch is.
    for under in [-1e-3, 0.0, 1e-3] {
        let tall = |from, to| cylinder(*up.frame(), radius, FULL, (from, to));
        let long = |from, to| cylinder(*across.frame(), other, FULL, (from, to));
        for (a, b, whole) in [
            (up, long(-10.0, c - under), true),
            (tall(-10.0, h - under), across, true),
            (up, long(c - under, 10.0), false),
            (tall(h - under, 10.0), across, false),
        ] {
            for (first, second) in both_ways(&a, &b) {
                let result = checked(first, second);
                let found = (result.curves().len(), result.points().len());
                let closed = result.curves().iter().filter(|c| c.closed).count();
                let expected = match (whole, under > 0.0, under == 0.0) {
                    (true, false, _) => (1, 0, 1),
                    (true, true, _) | (false, true, _) => (1, 0, 0),
                    (false, _, true) => (0, 1, 0),
                    (false, _, false) => (0, 0, 0),
                };
                assert_eq!((found.0, found.1, closed), expected, "{under}: {result:?}");
                expect_on_both(&a, &b, &result);
            }
        }
    }
}

#[test]
fn moving_both_cylinders_moves_the_loop() {
    let a = upright(0.0, 0.0, 2.0, FULL, (-20.0, 20.0));
    let b = slanted(3.0, FRAC_PI_3, 2.5, 20.0);
    let still = checked(&a, &b);
    let mut rng = Rng::new(1517);
    for case in 0..8 {
        let motion = rng.motion();
        let (p, q) = (moved(&a, &motion), moved(&b, &motion));
        let result = solve(&p, &q, tol());
        expect_one_loop(&result);
        check_intersection(&p, &q, &result, tol(), &CheckOptions::default());
        let curve = &still.curves()[0].curve;
        let domain = curve.domain();
        for i in 0..=40 {
            let t = domain.start() + domain.length() * f64::from(i) / 40.0;
            let at = curve.evaluate(t.min(domain.end())).unwrap();
            let off = distance_to(&result, motion.apply_point(at).unwrap());
            assert!(off < tol().linear(), "{case}: {off}");
        }
    }
}

#[test]
fn loops_of_radii_too_large_are_a_typed_error() {
    let overflow = IntersectError::Geometry(GeometryError::Overflow);
    for (radius, overflows) in [(1e8, false), (6.70e153, false), (6.71e153, true)] {
        for heights in [(-10.0, 10.0), (0.5, 1.0)] {
            let a = upright(
                0.0,
                0.0,
                radius,
                FULL,
                (heights.0 * radius, heights.1 * radius),
            );
            let b = slanted(2.0 * radius, FRAC_PI_2, 1.5 * radius, 10.0 * radius);
            for (first, second) in both_ways(&a, &b) {
                let error = intersect_surfaces(first, second, tol()).unwrap_err();
                if overflows {
                    assert_eq!(error, overflow, "{radius:e}");
                } else {
                    assert!(
                        matches!(error, IntersectError::ToleranceNotMet { .. }),
                        "{radius:e}: {error:?}"
                    );
                }
            }
        }
    }
}
