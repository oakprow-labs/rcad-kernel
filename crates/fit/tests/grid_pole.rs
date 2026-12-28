//! Behavioural tests for a side of a grid that is one point, such as a pole.
//!
//! `least_squares_surface` and `approximate_surface` hold such a side at its
//! point; the functions for rows of numbers never do. Expected control points
//! were worked apart from this crate, by solving the whole constrained system
//! at once in exact rationals. The other checks use the textbook basis in
//! `support`, or the shape the grid was sampled from.

use crate::support;

use geometry::{GeometryError, Point3, Surface, Vector3};
use nurbs::{KnotVector, NurbsSurface};
use rcad_fit::{
    Direction, FitError, FitTolerance, ParameterFault, Parameterization, RANK_RATIO_MIN,
    StopReason, SurfaceLimits, approximate_surface, approximate_surface_control_points,
    grid_parameters, least_squares_surface, least_squares_surface_control_points,
};
use std::f64::consts::{FRAC_PI_2, PI};
use support::{Random, naive_basis};

const LIMIT: f64 = 16.0 * f64::EPSILON;

fn knots(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn even(count: usize) -> Vec<f64> {
    (0..count).map(|i| i as f64 / (count - 1) as f64).collect()
}

fn rows(points: &[Point3]) -> Vec<[f64; 3]> {
    points.iter().map(|p| [p.x, p.y, p.z]).collect()
}

fn bits(points: &[Point3]) -> Vec<[u64; 3]> {
    rows(points).iter().map(|r| r.map(f64::to_bits)).collect()
}

/// The control points of one side: `u` at its start and end, then `v`.
fn side(surface: &NurbsSurface, which: usize) -> Vec<Point3> {
    let nu = surface.u_knots().control_point_count();
    let nv = surface.v_knots().control_point_count();
    let net = surface.control_points();
    match which {
        0 => net[..nv].to_vec(),
        1 => net[(nu - 1) * nv..].to_vec(),
        2 => net.iter().step_by(nv).copied().collect(),
        _ => net.iter().skip(nv - 1).step_by(nv).copied().collect(),
    }
}

fn is_at(side: &[Point3], point: Point3) -> bool {
    bits(side).iter().all(|&b| b == bits(&[point])[0])
}

fn is_one_point(side: &[Point3]) -> bool {
    is_at(side, side[0])
}

/// The fit of points, and whether it has the bits of the fit of rows, which
/// holds no side.
fn fit_and_is_free(
    u_knots: &KnotVector,
    v_knots: &KnotVector,
    up: &[f64],
    vp: &[f64],
    points: &[Point3],
) -> (NurbsSurface, bool) {
    let surface = least_squares_surface(u_knots.clone(), v_knots.clone(), up, vp, points).unwrap();
    let free =
        least_squares_surface_control_points(u_knots, v_knots, up, vp, &rows(points)).unwrap();
    let same = free
        .iter()
        .map(|r| r.map(f64::to_bits))
        .eq(bits(surface.control_points()));
    (surface, same)
}

/// The grid with `u` and `v` exchanged, for `mv` points along `v`.
fn exchanged(points: &[Point3], mv: usize) -> Vec<Point3> {
    (0..mv)
        .flat_map(|l| points.iter().skip(l).step_by(mv).copied())
        .collect()
}

/// Whether no side is held, which has to be so with `u` and `v` exchanged too.
fn is_free(
    u_knots: &KnotVector,
    v_knots: &KnotVector,
    up: &[f64],
    vp: &[f64],
    points: &[Point3],
) -> bool {
    let (_, free) = fit_and_is_free(u_knots, v_knots, up, vp, points);
    let turned = exchanged(points, vp.len());
    let (_, turned_free) = fit_and_is_free(v_knots, u_knots, vp, up, &turned);
    assert_eq!(free, turned_free, "one of u and v alone");
    free
}

fn direction(longitude: f64, latitude: f64) -> Vector3 {
    Vector3::new(
        latitude.cos() * longitude.cos(),
        latitude.cos() * longitude.sin(),
        latitude.sin(),
    )
}

/// Three quarters of a turn of longitude along `u`, latitude 0 to 90 degrees
/// along `v`: the side at the end of `v` is the pole, one point exactly or
/// what `cos(pi / 2)` leaves, which is about 6e-17.
fn cap(nu: usize, nv: usize, radius: f64, centre: Point3, exact: bool) -> Vec<Point3> {
    (0..nu * nv)
        .map(|q| {
            let longitude = 1.5 * PI * (q / nv) as f64 / (nu - 1) as f64;
            let latitude = FRAC_PI_2 * (q % nv) as f64 / (nv - 1) as f64;
            let along = if exact && q % nv == nv - 1 {
                Vector3::new(0.0, 0.0, 1.0)
            } else {
                direction(longitude, latitude)
            };
            centre + along * radius
        })
        .collect()
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

fn limits(tolerance: f64) -> SurfaceLimits {
    SurfaceLimits {
        tolerance: FitTolerance::new(tolerance).unwrap(),
        max_u_interior_knots: 30,
        max_v_interior_knots: 14,
    }
}

// ---- 1: the whole constrained system solved at once, in exact rationals ----

#[test]
fn a_held_side_leaves_the_exact_minimiser_of_the_rest() {
    // Degree 2 each way, a knot at 1/2 each way. 9 by 7 points:
    // x = ((3k + 5l) mod 7) / 4, y = ((k^2 + 2l) mod 5) / 8 and
    // z = ((k + l^2) mod 3) / 2, but for the last line, which is one point.
    let k = knots(2, &[0.5]);
    let pole = Point3::new(0.5, -0.25, 1.0);
    let vp = [0.0, 0.125, 0.375, 0.5, 0.625, 0.875, 1.0];
    let points: Vec<Point3> = (0..9u32)
        .flat_map(|k| (0..7u32).map(move |l| (k, l)))
        .map(|(k, l)| match l {
            6 => pole,
            _ => Point3::new(
                f64::from((3 * k + 5 * l) % 7) / 4.0,
                f64::from((k * k + 2 * l) % 5) / 8.0,
                f64::from((k + l * l) % 3) / 2.0,
            ),
        })
        .collect();
    let surface = least_squares_surface(k.clone(), k, &even(9), &vp, &points).unwrap();
    // The 12 free control points solved for as one system: 217331/594735 and
    // so on.
    let expected = [
        [0.365424937156885, 0.02277618679671695, 0.21903980153116323],
        [1.0193784614028505, 0.4325602362753363, 0.8113398098618407],
        [0.8837069973359666, 0.279945409860414, 0.16053964447114338],
        [1.126599241679067, 0.6736830924042455, 0.71411368525041],
        [0.4951912565591347, -0.5826837013098016, 0.5324335546585792],
        [0.8630399240710976, 0.9900476007321388, 0.2941949590339209],
        [0.684711678310508, -0.06876312313713005, 0.2483062247848245],
        [0.4192759329276013, 0.4869896616165438, 0.8633809513983036],
        [1.1113580825786682, 0.2635964292019615, 0.23696947205232408],
        [0.3700454824417598, 0.5719829763752687, 0.6965903072185702],
        [1.471699242927395, -0.358704991094837, 0.4720492014396022],
        [0.3162223192860788, 0.8173202490745178, 0.21920779078841074],
    ];
    assert!(is_at(&side(&surface, 3), pole));
    let net = rows(surface.control_points());
    let free = net.chunks(4).flat_map(|line| &line[..3]);
    for (c, e) in free.zip(expected) {
        for x in 0..3 {
            assert!((c[x] - e[x]).abs() <= 1e-13, "{c:?} {e:?}");
        }
    }
}

// ---- 2: every combination of held sides ----

/// A 9 by 8 grid of coordinates up to 1 whose sides in `held` (bits 0 to 3:
/// `u` start and end, `v` start and end) are one point but for up to 4
/// EPSILON and the sign of 0.
fn grid_with_sides(held: usize) -> Vec<Point3> {
    let mut random = Random::new(0x901e);
    let (mu, mv) = (9, 8);
    // Opposite sides alone are different points. Sides that meet are not.
    let meet = held & 3 != 0 && held & 12 != 0;
    (0..mu * mv)
        .map(|q| {
            let (k, l) = (q / mv, q % mv);
            let on = [k == 0, k == mu - 1, l == 0, l == mv - 1];
            let which = (0..4).find(|&s| on[s] && held >> s & 1 == 1);
            let mut free = || random.between(-1.0, 1.0);
            let point = [free(), free(), free()];
            let Some(which) = which else {
                return Point3::new(point[0], point[1], point[2]);
            };
            let noise = |step: usize| ((q * step + which) % 5) as f64 * f64::EPSILON;
            let x = if meet {
                0.25
            } else {
                0.25 + which as f64 / 8.0
            };
            let y = if q % 2 == 0 { 0.0 } else { -0.0 };
            Point3::new(x + noise(3), y, -0.5 - noise(2))
        })
        .collect()
}

/// Checks that the sides in `held` are at their first point, or all at one
/// where sides meet, and that no other side is one point.
fn check_sides(held: usize, points: &[Point3], surface: &NurbsSurface) {
    let first = [0, 8 * 8, 0, 7].map(|q| points[q]);
    let meet = held & 3 != 0 && held & 12 != 0;
    for (s, &own) in first.iter().enumerate() {
        let side = side(surface, s);
        if held >> s & 1 == 0 {
            assert!(!is_one_point(&side), "{held:04b} {s}");
            continue;
        }
        let point = match (meet, held & 1) {
            (false, _) => own,
            (true, 1) => first[0],
            (true, _) => first[1],
        };
        assert!(is_at(&side, point), "{held:04b} {s}: {side:?}");
    }
}

#[test]
fn every_combination_of_held_sides_is_held_and_least() {
    let (ku, kv) = (knots(3, &[0.5]), knots(2, &[0.3, 0.6]));
    let (up, vp) = (even(9), even(8));
    let (nu, nv) = (ku.control_point_count(), kv.control_point_count());
    for held in 0..16usize {
        let points = grid_with_sides(held);
        let (surface, free) = fit_and_is_free(&ku, &kv, &up, &vp, &points);
        assert_eq!(free, held == 0, "{held:04b}");
        check_sides(held, &points, &surface);

        // No free control point can be moved to make the sum of squares
        // smaller: the misses are orthogonal to the basis function of each.
        let misses: Vec<Vector3> = (0..points.len())
            .map(|q| surface.point_at(up[q / 8], vp[q % 8]).unwrap() - points[q])
            .collect();
        for i in 0..nu {
            for j in 0..nv {
                let on = [i == 0, i == nu - 1, j == 0, j == nv - 1];
                if (0..4).any(|s| on[s] && held >> s & 1 == 1) {
                    continue;
                }
                let mut sum = Vector3::new(0.0, 0.0, 0.0);
                for (q, &miss) in misses.iter().enumerate() {
                    sum = sum
                        + miss
                            * naive_basis(ku.as_slice(), i, 3, up[q / 8])
                            * naive_basis(kv.as_slice(), j, 2, vp[q % 8]);
                }
                assert!(sum.length() < 1e-13, "{held:04b} ({i}, {j}): {sum:?}");
            }
        }

        let (other, _) = fit_and_is_free(&kv, &ku, &vp, &up, &exchanged(&points, 8));
        for i in 0..nu {
            for j in 0..nv {
                let a = surface.control_points()[i * nv + j];
                let b = other.control_points()[j * nu + i];
                assert!((a - b).length() < 1e-12, "{held:04b} ({i}, {j})");
            }
        }
    }
}

#[test]
fn an_approximation_holds_every_combination_of_sides() {
    // On domains other than 0 to 1. The first fit, without a knot, misses by
    // 1.63 to 1.93.
    let up: Vec<f64> = (0..9).map(|k| f64::from(k) - 3.0).collect();
    let vp: Vec<f64> = (0..8).map(|l| 10.0 + f64::from(l) / 4.0).collect();
    for (held, takes_knots) in (0..16).flat_map(|h| [(h, false), (h, true)]) {
        let points = grid_with_sides(held);
        let limits = limits(if takes_knots { 1.5 } else { 2.0 });
        let fit = approximate_surface(3, 2, &up, &vp, &points, limits).unwrap();
        let (ku, kv) = (fit.surface.u_knots(), fit.surface.v_knots());
        let added = ku.control_point_count() + kv.control_point_count() - 7;
        assert_eq!(added > 0, takes_knots, "{held:04b}");
        check_sides(held, &points, &fit.surface);

        // On the knots it chose, it is the least-squares surface.
        let (again, free) = fit_and_is_free(ku, kv, &up, &vp, &points);
        assert_eq!(free, held == 0, "{held:04b}");
        assert_eq!(
            bits(again.control_points()),
            bits(fit.surface.control_points())
        );
    }
}

// ---- 3 to 5: which sides are held, at the limit ----

#[test]
fn a_side_is_held_at_its_limit_and_not_past_it() {
    // The largest coordinate is exactly 1, so the limit is 16 EPSILON. The
    // pole is (0, 0, 1), where a step up from the limit can be told in x and
    // y, and one of EPSILON / 2 below it in z.
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let (up, vp) = (even(9), even(7));
    let run = |moves: &[(usize, Vector3)]| {
        let mut points = cap(9, 7, 1.0, ORIGIN, true);
        for &(k, by) in moves {
            points[k * 7 + 6] = points[k * 7 + 6] + by;
        }
        let (surface, free) = fit_and_is_free(&ku, &kv, &up, &vp, &points);
        let held = is_at(&side(&surface, 3), points[6]);
        assert_ne!(held, free, "{moves:?}");
        assert_eq!(free, is_free(&ku, &kv, &up, &vp, &points));
        held
    };
    let x = |by: f64| Vector3::new(by, 0.0, 0.0);
    let y = |by: f64| Vector3::new(0.0, by, 0.0);
    let z = |by: f64| Vector3::new(0.0, 0.0, by);
    let over = LIMIT.next_up();
    for k in [1, 8] {
        for at in [x(LIMIT), x(-LIMIT), y(LIMIT), y(-LIMIT), z(-LIMIT)] {
            assert!(run(&[(k, at)]), "{k} {at:?}");
        }
        for past in [x(over), x(-over), y(over), z(-LIMIT - f64::EPSILON / 2.0)] {
            assert!(!run(&[(k, past)]), "{k} {past:?}");
        }
    }
    // Each point is measured from the first, not from the others.
    assert!(run(&[(1, x(LIMIT)), (2, x(-LIMIT))]));
    assert!(!run(&[(0, x(LIMIT)), (2, x(-LIMIT))]));
}

#[test]
fn the_limit_grows_with_negative_coordinates_too() {
    // About (-10, -10, -10) with radius 1: one step of a coordinate of the pole
    // is 8 EPSILON, and the largest coordinate has no sign.
    let mut points = cap(9, 7, 1.0, Point3::new(-10.0, -10.0, -10.0), true);
    points[13].x = points[13].x.next_up();
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let (surface, free) = fit_and_is_free(&ku, &kv, &even(9), &even(7), &points);
    assert!(!free && is_at(&side(&surface, 3), points[6]));
}

#[test]
fn the_limit_comes_from_the_largest_coordinate_of_the_whole_grid() {
    // One coordinate is -4 and the others are from -1 to 1, so the limit is 64
    // EPSILON. It is each coordinate of each point off the pole in turn. In the
    // last grid it is `z` of the pole itself, at 4.
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let (up, vp) = (even(9), even(7));
    let unit = rows(&cap(9, 7, 1.0, ORIGIN, true));
    let off_the_pole = (0..63).filter(|q| q % 7 != 6);
    let mut grids: Vec<_> = off_the_pole
        .flat_map(|q| (0..3).map(move |x| (q, x)))
        .map(|(q, x)| {
            let mut grid = unit.clone();
            grid[q][x] = -4.0;
            grid
        })
        .collect();
    let mut far_pole = unit;
    far_pole
        .iter_mut()
        .skip(6)
        .step_by(7)
        .for_each(|p| p[2] = 4.0);
    grids.push(far_pole);
    for (which, mut grid) in grids.into_iter().enumerate() {
        for (x, held) in [(4.0 * LIMIT, true), ((4.0 * LIMIT).next_up(), false)] {
            grid[13][0] = x;
            let mut points: Vec<Point3> =
                grid.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect();
            assert_eq!(is_free(&ku, &kv, &up, &vp, &points), !held, "{which} {x:e}");
            // And with the pole at the start.
            points.reverse();
            assert_eq!(is_free(&ku, &kv, &up, &vp, &points), !held, "{which} {x:e}");
        }
    }
}

#[test]
fn a_pole_at_the_origin_is_held() {
    // Its points are about 1e-16 from the origin and from each other, so they
    // differ by far more than the share of their own coordinates.
    let points = cap(9, 7, 1.0, Point3::new(0.0, 0.0, -1.0), false);
    let pole = points[6];
    let own = (pole - ORIGIN).length();
    assert!(own < 1e-16 && (points[62] - pole).length() > LIMIT * own);
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let (surface, free) = fit_and_is_free(&ku, &kv, &even(9), &even(7), &points);
    assert!(!free && is_at(&side(&surface, 3), pole));
}

#[test]
fn equal_points_are_held_where_the_limit_underflows() {
    // The largest coordinate is about 1e-310, and 16 EPSILON of it is 0.
    let mut points = cap(9, 7, 1e-310, ORIGIN, true);
    assert_eq!(LIMIT * points[0].x, 0.0);
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let (surface, free) = fit_and_is_free(&ku, &kv, &even(9), &even(7), &points);
    assert!(!free && is_at(&side(&surface, 3), points[6]));
    points[13].x = f64::from_bits(1);
    assert!(fit_and_is_free(&ku, &kv, &even(9), &even(7), &points).1);
}

#[test]
fn only_lines_exactly_at_the_end_of_the_domain_are_held() {
    let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
    let points = cap(9, 7, 1.0, ORIGIN, true);
    let mut turned = points.clone();
    for line in turned.chunks_mut(7) {
        line.reverse();
    }
    let mut vp = even(7);
    assert!(!is_free(&ku, &kv, &even(9), &vp, &points));
    assert!(!is_free(&ku, &kv, &even(9), &vp, &turned));
    vp[6] = 1.0f64.next_down();
    assert!(is_free(&ku, &kv, &even(9), &vp, &points));
    vp[0] = 0.0f64.next_up();
    assert!(is_free(&ku, &kv, &even(9), &vp, &turned));
}

#[test]
fn every_line_at_the_end_has_to_be_the_point() {
    // Two lines at v = 1, and then two at v = 0 with every line turned round.
    let (ku, kv, up) = (knots(3, &[0.5]), knots(3, &[]), even(9));
    let pole = Point3::new(0.0, 0.0, 1.0);
    let other = Point3::new(0.0, 0.0, 0.875);
    for (at, end, which) in [(7, 1.0, 3), (0, 0.0, 2)] {
        let mut vp = even(7);
        vp.insert(at, end);
        let with = |last: Point3| -> Vec<Point3> {
            let mut points = Vec::new();
            for line in cap(9, 7, 1.0, ORIGIN, true).chunks(7) {
                let mut line = [line, &[last]].concat();
                if at == 0 {
                    line.reverse();
                }
                points.extend(line);
            }
            points
        };
        let (surface, _) = fit_and_is_free(&ku, &kv, &up, &vp, &with(pole));
        assert!(is_at(&side(&surface, which), pole), "{end}");
        assert!(!is_free(&ku, &kv, &up, &vp, &with(pole)), "{end}");
        assert!(is_free(&ku, &kv, &up, &vp, &with(other)), "{end}");
    }
}

// ---- 6 and 7: spheres and a cone ----

#[test]
fn a_sphere_from_pole_to_pole_keeps_both() {
    let points: Vec<Point3> = (0..9 * 13)
        .map(|q| {
            let latitude = PI * ((q % 13) as f64 / 12.0 - 0.5);
            ORIGIN + direction(1.5 * PI * (q / 13) as f64 / 8.0, latitude)
        })
        .collect();
    // `cos(pi / 2)` leaves each pole spread by about 1e-16.
    assert!(points[12] != points[25] && points[0] != points[13]);
    let k = knots(3, &[0.5]);
    let surface = least_squares_surface(k.clone(), k, &even(9), &even(13), &points).unwrap();
    assert!(is_at(&side(&surface, 2), points[0]));
    assert!(is_at(&side(&surface, 3), points[12]));
}

#[test]
fn the_normal_beside_a_pole_points_out_of_the_sphere() {
    let far = Point3::new(1e6, 1e6, 1e6);
    for (radius, centre) in [(1e-3, ORIGIN), (1.0, ORIGIN), (1e3, ORIGIN), (1.0, far)] {
        let points = cap(9, 7, radius, centre, false);
        let (ku, kv) = (knots(3, &[0.5]), knots(3, &[]));
        let surface = least_squares_surface(ku, kv, &even(9), &even(7), &points).unwrap();
        for i in 0..=100 {
            let u = f64::from(i) / 100.0;
            assert_eq!(
                surface.normal(u, 1.0),
                Err(GeometryError::UndefinedNormal { u, v: 1.0 })
            );
            for off in [1e-3, 1e-6, 1e-9] {
                let normal = surface.normal(u, 1.0 - off).unwrap();
                let out = normal.dot(direction(1.5 * PI * u, FRAC_PI_2 * (1.0 - off)));
                assert!(out >= 0.9996, "{radius} {u} {off}: {out}");
            }
        }
    }
}

#[test]
fn the_normal_beside_the_tip_of_a_cone_turns_with_the_cone() {
    // Three quarters of a turn about z, the tip at (0, 0, 1). Knots along `v` do
    // not make the surface smooth there, since the cone is not.
    let normal =
        |u: f64| (direction(1.5 * PI * u, 0.0) + Vector3::new(0.0, 0.0, 1.0)) * 0.5f64.sqrt();
    let points: Vec<Point3> = (0..33 * 17)
        .map(|q| {
            let (u, v) = ((q / 17) as f64 / 32.0, (q % 17) as f64 / 16.0);
            ORIGIN + direction(1.5 * PI * u, 0.0) * (1.0 - v) + Vector3::new(0.0, 0.0, v)
        })
        .collect();
    for interior in [vec![], vec![0.25, 0.5, 0.75]] {
        let (ku, kv) = (knots(3, &[0.25, 0.5, 0.75]), knots(3, &interior));
        let surface = least_squares_surface(ku, kv, &even(33), &even(17), &points).unwrap();
        assert!(is_at(&side(&surface, 3), points[16]));
        for i in 0..=100 {
            let u = f64::from(i) / 100.0;
            let n = surface.normal(u, 1.0 - 1e-7).unwrap();
            assert!(n.dot(normal(u)) >= 0.9998, "{u}: {n:?}");
        }
    }
}

// ---- 8: the fit to a tolerance ----

#[test]
fn a_grid_without_a_one_point_side_is_fitted_as_rows_are() {
    let mut random = Random::new(8);
    let points: Vec<Point3> = (0..99)
        .map(|q| Point3::new((q / 9) as f64, (q % 9) as f64, random.between(0.0, 1.0)))
        .collect();
    let (up, vp) = (even(11), even(9));
    let (ku, kv) = (knots(3, &[0.5]), knots(2, &[0.25]));
    assert!(fit_and_is_free(&ku, &kv, &up, &vp, &points).1);

    let of_points = approximate_surface(3, 2, &up, &vp, &points, limits(0.2)).unwrap();
    let of_rows =
        approximate_surface_control_points(3, 2, &up, &vp, &rows(&points), limits(0.2)).unwrap();
    assert_eq!(of_points.surface.u_knots(), &of_rows.u_knots);
    assert_eq!(of_points.surface.v_knots(), &of_rows.v_knots);
    assert_eq!(
        rows(of_points.surface.control_points()),
        of_rows.control_points
    );
    assert_eq!(of_points.max_residual, of_rows.max_residual);
}

#[test]
fn an_approximation_keeps_the_pole_at_every_tolerance() {
    // The largest angle, in degrees, between the normal beside the pole and
    // the axis: it falls with the tolerance, and is not zero.
    for (tolerance, tilt) in [(1e-2, 1.5), (1e-3, 0.5), (1e-4, 0.1)] {
        for exact in [true, false] {
            let points = cap(33, 17, 1.0, ORIGIN, exact);
            let t = grid_parameters(&points, 33, 17, Parameterization::default()).unwrap();
            let fit = approximate_surface(3, 3, &t.u, &t.v, &points, limits(tolerance)).unwrap();
            assert!(fit.max_residual <= tolerance);
            assert!(is_at(&side(&fit.surface, 3), points[16]), "{tolerance}");
            let mut worst = 0.0f64;
            for i in 0..=200 {
                let n = fit
                    .surface
                    .normal(f64::from(i) / 200.0, 1.0 - 1e-7)
                    .unwrap();
                worst = worst.max(n.x.hypot(n.y).atan2(n.z).to_degrees());
            }
            assert!(worst < tilt, "{tolerance} {exact}: {worst}");

            // On the knots it chose, the fit is the least-squares surface.
            let (ku, kv) = (fit.surface.u_knots(), fit.surface.v_knots());
            let (again, free) = fit_and_is_free(ku, kv, &t.u, &t.v, &points);
            assert!(!free);
            assert_eq!(
                bits(again.control_points()),
                bits(fit.surface.control_points())
            );
        }
    }
}

#[test]
fn keeping_a_pole_can_take_another_knot() {
    // With a knot at 1/2 along `u` the surface misses this cap by 0.03553 if its
    // pole is free and by 0.03560 if it is held (case S2 of the corpus).
    let (up, vp) = (even(9), even(7));
    let points = cap(9, 7, 1.0, ORIGIN, true);
    let enough = limits(0.03557);
    let one_knot = SurfaceLimits {
        max_u_interior_knots: 1,
        max_v_interior_knots: 0,
        ..enough
    };
    let of_rows =
        approximate_surface_control_points(3, 3, &up, &vp, &rows(&points), one_knot).unwrap();
    assert_eq!(of_rows.u_knots, knots(3, &[0.5]));
    match approximate_surface(3, 3, &up, &vp, &points, one_knot).unwrap_err() {
        FitError::SurfaceToleranceNotMet {
            reason: StopReason::KnotBudget,
            achieved,
            ..
        } => assert!((achieved - 3.5600316560898855e-2).abs() < 1e-12),
        other => panic!("{other:?}"),
    }
    let fit = approximate_surface(3, 3, &up, &vp, &points, enough).unwrap();
    // The cap is its own mirror image in `u`, so the knot beside 1/2 is as good
    // at 1/8 as at 7/8, and the last bits of the sines decide.
    let taken = fit.surface.u_knots();
    assert!(
        [[0.125, 0.5], [0.5, 0.875]]
            .iter()
            .any(|pair| taken == &knots(3, pair)),
        "{taken:?}"
    );
    assert!(fit.surface.v_knots() == &knots(3, &[]));
    assert!(is_at(&side(&fit.surface, 3), points[6]));
}

#[test]
fn a_tolerance_under_the_spread_of_a_held_pole_is_not_met() {
    // Three points with a step to a pole at the origin. The middle one of the
    // pole is off by the limit, and the held surface misses it by that much on
    // any knots.
    let (up, vp) = (even(3), even(2));
    let points = [
        Point3::new(0.0, 1.0, 0.0),
        ORIGIN,
        Point3::new(0.5, 1.0, 0.0),
        Point3::new(LIMIT, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        ORIGIN,
    ];
    let fit = approximate_surface(1, 1, &up, &vp, &points, limits(LIMIT)).unwrap();
    assert!(is_at(&side(&fit.surface, 3), ORIGIN));
    assert_eq!((fit.max_residual, fit.worst), (LIMIT, (1, 1)));

    let under = limits(LIMIT.next_down());
    match approximate_surface(1, 1, &up, &vp, &points, under).unwrap_err() {
        FitError::SurfaceToleranceNotMet { achieved, .. } => assert_eq!(achieved, LIMIT),
        other => panic!("{other:?}"),
    }
    let of_rows = approximate_surface_control_points(1, 1, &up, &vp, &rows(&points), under);
    assert!(of_rows.is_ok());
}

// ---- 9: rows of numbers hold nothing ----

#[test]
fn a_level_edge_of_a_height_field_is_not_held() {
    // Heights 1 all along v = 1, and x^2 + y below it. The best quadratic with
    // a free edge is not level there.
    let (up, vp) = (even(5), even(5));
    let heights: Vec<[f64; 1]> = (0..25)
        .map(|q| match q % 5 {
            4 => [1.0],
            l => [up[q / 5] * up[q / 5] + vp[l]],
        })
        .collect();
    let k = knots(2, &[]);
    let net = least_squares_surface_control_points(&k, &k, &up, &vp, &heights).unwrap();
    let edge: Vec<f64> = net.iter().skip(2).step_by(3).map(|c| c[0]).collect();
    assert!((edge[2] - edge[0]).abs() > 0.1, "{edge:?}");
    let fit = approximate_surface_control_points(2, 2, &up, &vp, &heights, limits(10.0)).unwrap();
    assert_eq!(fit.control_points, net);
}

// ---- 10: what is refused ----

/// Whether the points and the rows of a grid are accepted, which is 0 at its
/// one-point side and nowhere else. A refusal has to be by the rank check in
/// `v`.
fn accepted(v_knots: &KnotVector, vp: &[f64], pole: f64) -> [bool; 2] {
    let (k, up) = (knots(1, &[]), even(3));
    let points: Vec<Point3> = up
        .iter()
        .flat_map(|&u| vp.iter().map(move |&v| (u, (v - pole).abs())))
        .map(|(u, r)| Point3::new(r * u, r, 0.0))
        .collect();
    let checked = |error: FitError| match error {
        FitError::GridParameters {
            direction: Direction::V,
            fault: ParameterFault::RankDeficient { ratio, .. },
        } => assert!(ratio < RANK_RATIO_MIN),
        other => panic!("{other:?}"),
    };
    let of_points = least_squares_surface(k.clone(), v_knots.clone(), &up, vp, &points);
    let of_rows = least_squares_surface_control_points(&k, v_knots, &up, vp, &rows(&points));
    [
        of_points.map(|_| ()).map_err(checked).is_ok(),
        of_rows.map(|_| ()).map_err(checked).is_ok(),
    ]
}

#[test]
fn the_rank_check_looks_at_the_free_control_points_alone() {
    // Two lines at the pole: the free ratio is 3 * 3.6e-13 over sqrt(2), and
    // without the pole's control points it is over 1.
    let vp = [0.0, 0.5, 1.0 - 3.6e-13, 1.0, 1.0];
    assert_eq!(accepted(&knots(3, &[]), &vp, 1.0), [true, false]);

    // One line at the pole, and lines beside it that bear on its control
    // points more than on any other: 1.8e-12 against 8.3e-13.
    let k = knots(1, &[0.25, 0.5, 0.75]);
    let gap = 2f64.powi(-41);
    let vp = [
        0.0,
        0.25,
        0.75 - gap,
        0.75,
        0.975,
        0.975,
        0.975,
        0.975,
        0.975,
        1.0,
    ];
    assert_eq!(accepted(&k, &vp, 1.0), [true, false]);

    // The other way about: 100 lines that bear most on the control points next
    // to a pole at the start weigh more once the pole's are known: 7.9e-13
    // against 1.1e-12.
    let mut vp = vec![0.0];
    vp.extend([0.225; 100]);
    vp.extend([0.25, 0.25 + 4.0 * gap, 0.75, 1.0]);
    assert_eq!(accepted(&k, &vp, 0.0), [false, true]);
}

#[test]
fn a_grid_with_a_pole_has_the_errors_of_its_rows() {
    let k = knots(1, &[0.5]);
    let ok = [0.0, 0.5, 1.0];
    let pole = Point3::new(1.0, 2.0, 3.0);
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    // The side at the end of v is the pole.
    let grid = |mu: usize| -> Vec<Point3> {
        (0..mu * 3)
            .map(|q| match q % 3 {
                2 => pole,
                l => Point3::new((q / 3) as f64, l as f64, 0.0),
            })
            .collect()
    };
    let mut bad = grid(3);
    bad[5] = nan;
    let cases: [(&[f64], &[f64], Vec<Point3>); 8] = [
        (&[0.0, 2.0, 1.0], &ok, bad[..8].to_vec()),
        (&[0.0, 2.0, 1.0], &ok, bad),
        (&[0.0, f64::NAN, 1.0], &ok, grid(3)),
        (&ok, &[0.0, 0.5, 1.0f64.next_up()], grid(3)),
        (&ok, &[0.5, 0.0, 1.0], grid(3)),
        // The middle function, and then the first, without a line.
        (&ok, &[0.0, 1.0, 1.0], grid(3)),
        (&ok, &[0.5, 0.5, 1.0], grid(3)),
        (&[], &ok, Vec::new()),
    ];
    for (up, vp, points) in cases {
        let of_rows = least_squares_surface_control_points(&k, &k, up, vp, &rows(&points));
        let of_points = least_squares_surface(k.clone(), k.clone(), up, vp, &points);
        // As text, since NaN is not equal to itself.
        assert_eq!(
            format!("{:?}", of_points.unwrap_err()),
            format!("{:?}", of_rows.unwrap_err())
        );
    }
    // The parameters before the points, and then the first bad point.
    let run = |up: &[f64], points: &[Point3]| {
        approximate_surface(1, 1, up, &ok, points, limits(1e-3)).unwrap_err()
    };
    let mut bad = grid(3);
    bad[5] = nan;
    bad[8] = nan;
    assert_eq!(
        run(&[0.0, 1.0, 0.5], &bad),
        FitError::GridParameters {
            direction: Direction::U,
            fault: ParameterFault::NotSorted { index: 2 }
        }
    );
    assert_eq!(run(&ok, &bad), FitError::NonFinitePoint { index: 5 });
}
