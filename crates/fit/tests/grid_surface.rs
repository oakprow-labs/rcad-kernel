//! Behavioural tests for the least-squares surface on given knots.
//!
//! Expected values were worked apart from this crate, by solving the whole
//! system at once in exact rationals, or come from surfaces evaluated by the
//! textbook basis in `support`.

use crate::support;

use geometry::Point3;
use nurbs::KnotVector;
use rcad_fit::{
    Direction, FitError, ParameterFault, RANK_RATIO_MIN, least_squares_surface,
    least_squares_surface_control_points,
};
use support::{Random, column_bits, naive_spline};

fn knots(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn even(count: usize) -> Vec<f64> {
    (0..count).map(|i| i as f64 / (count - 1) as f64).collect()
}

/// Sorted parameters from 0 to 1, each moved by up to a third of a step.
fn uneven(count: usize, random: &mut Random) -> Vec<f64> {
    let step = 1.0 / (count - 1) as f64;
    (0..count)
        .map(|i| match i {
            0 => 0.0,
            i if i == count - 1 => 1.0,
            i => i as f64 * step + random.between(-step / 3.0, step / 3.0),
        })
        .collect()
}

/// The surface of a net at `(u, v)`, by the definition of the basis: the
/// control points along `v` are mixed by the basis in `u` at `u`, and the
/// spline they make is taken at `v`.
fn naive_surface(
    (ku, pu): (&KnotVector, usize),
    (kv, pv): (&KnotVector, usize),
    net: &[[f64; 3]],
    u: f64,
    v: f64,
) -> [f64; 3] {
    let nv = kv.control_point_count();
    let mut along_v = vec![[0.0; 3]; nv];
    for i in 0..ku.control_point_count() {
        let b = support::naive_basis(ku.as_slice(), i, pu, u);
        for j in 0..nv {
            for x in 0..3 {
                along_v[j][x] += b * net[i * nv + j][x];
            }
        }
    }
    naive_spline(kv.as_slice(), pv, &along_v, v)
}

fn sample(
    ku: &KnotVector,
    kv: &KnotVector,
    net: &[[f64; 3]],
    up: &[f64],
    vp: &[f64],
) -> Vec<[f64; 3]> {
    let (pu, pv) = (ku.degree(), kv.degree());
    up.iter()
        .flat_map(|&u| vp.iter().map(move |&v| (u, v)))
        .map(|(u, v)| naive_surface((ku, pu), (kv, pv), net, u, v))
        .collect()
}

fn random_net(count: usize, random: &mut Random) -> Vec<[f64; 3]> {
    (0..count)
        .map(|_| std::array::from_fn(|_| random.between(-5.0, 5.0)))
        .collect()
}

// ---- 1: the layout of the net: control point (i, j) is at i * nv + j ----

#[test]
fn the_net_has_v_running_fastest() {
    // Degree 1 in u (2 control points), degree 2 in v (3): the two counts
    // differ, so a net with u and v exchanged is visibly wrong. Each row of
    // data is a quadratic through three points, fixed by hand: the middle
    // control point of [0, 1, 4] at 0, 1/2, 1 is 2 * 1 - (0 + 4) / 2 = 0, and
    // [3, 2, 1] is a line.
    let (ku, kv) = (knots(1, &[]), knots(2, &[]));
    let rows = [[0.0], [1.0], [4.0], [3.0], [2.0], [1.0]];
    let net = least_squares_surface_control_points(&ku, &kv, &[0.0, 1.0], &[0.0, 0.5, 1.0], &rows)
        .unwrap();
    let expected = [0.0, 0.0, 4.0, 3.0, 2.0, 1.0];
    assert_eq!(net.len(), 6);
    for (c, e) in net.iter().zip(expected) {
        assert!(close(c[0], e, 1e-14), "{net:?}");
    }
}

// ---- 2: a known surface is recovered from its own samples ----

#[test]
fn a_known_surface_is_recovered_from_its_samples() {
    let mut random = Random::new(0x5eed);
    let (ku, kv) = (knots(2, &[0.5]), knots(3, &[0.3, 0.8]));
    let net = random_net(
        ku.control_point_count() * kv.control_point_count(),
        &mut random,
    );
    // 9 by 12 samples for 4 by 6 control points.
    let (up, vp) = (uneven(9, &mut random), uneven(12, &mut random));
    let rows = sample(&ku, &kv, &net, &up, &vp);
    let found = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    assert_eq!(found.len(), net.len());
    for (f, n) in found.iter().zip(&net) {
        for x in 0..3 {
            assert!(close(f[x], n[x], 1e-10), "{f:?} against {n:?}");
        }
    }
}

// ---- 3: the whole tensor system solved at once, in exact rationals ----

#[test]
fn it_matches_the_exact_solution_of_an_over_determined_grid() {
    // Degrees (2, 1), interior knots 1/2 and 1/2. 9 by 7 rows of two numbers:
    // x = ((3k + 5l) mod 7) / 4, y = ((k^2 + 2l) mod 5) / 8.
    let (ku, kv) = (knots(2, &[0.5]), knots(1, &[0.5]));
    let up: Vec<f64> = (0..9).map(|k| k as f64 / 8.0).collect();
    let vp = [0.0, 0.125, 0.375, 0.5, 0.625, 0.875, 1.0];
    let rows: Vec<[f64; 2]> = (0..9)
        .flat_map(|k| (0..7).map(move |l| (k, l)))
        .map(|(k, l): (u32, u32)| {
            [
                f64::from((3 * k + 5 * l) % 7) / 4.0,
                f64::from((k * k + 2 * l) % 5) / 8.0,
            ]
        })
        .collect();
    let net = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    // Solved as one system of 12 unknowns: 1233079/2393820 and so on.
    let expected = [
        [0.5151093231738393, 0.09720655688397624],
        [0.8917110169798342, 0.33463668947539915],
        [0.7723241513564094, 0.15939168358523198],
        [0.9885734934122031, 0.4898017156081672],
        [0.7201893486839723, 0.08743024200013447],
        [0.5561424835618384, 0.4066415961577252],
        [0.6686396638009541, 0.016821291014839403],
        [0.6743112124832555, 0.3708830496464905],
        [0.9448935174741626, 0.16008797057184154],
        [0.5391512310867149, 0.44708248740506806],
        [0.9337659751638246, 0.12495927012056045],
        [0.685199806167548, 0.3417738175802692],
    ];
    assert_eq!(net.len(), 12);
    for (c, e) in net.iter().zip(expected) {
        assert!(
            close(c[0], e[0], 1e-13) && close(c[1], e[1], 1e-13),
            "{c:?} {e:?}"
        );
    }
}

#[test]
fn every_line_counts_also_at_equal_parameters() {
    // Degree 1 each way on one span: four control points. Three lines at v = 0
    // hold 0, 3 and 3 at u = 0, and 1, 1 and 4 at u = 1, so the control points
    // there are the means of all three, 2 and 2. The lines at v = 1 hold 5 and
    // 7 alone.
    let k = knots(1, &[]);
    let rows = [[0.0], [3.0], [3.0], [5.0], [1.0], [1.0], [4.0], [7.0]];
    let v = [0.0, 0.0, 0.0, 1.0];
    let net = least_squares_surface_control_points(&k, &k, &[0.0, 1.0], &v, &rows).unwrap();
    for (c, e) in net.iter().zip([2.0, 5.0, 2.0, 7.0]) {
        assert!(close(c[0], e, 1e-14), "{net:?}");
    }
}

// ---- 4: as many parameters as control points: the surface interpolates ----

#[test]
fn a_square_system_passes_through_every_point() {
    let mut random = Random::new(11);
    let (ku, kv) = (knots(3, &[0.4]), knots(2, &[]));
    let (up, vp) = (even(5), even(3));
    let rows: Vec<[f64; 3]> = (0..15)
        .map(|_| std::array::from_fn(|_| random.between(-3.0, 3.0)))
        .collect();
    let net = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    let back = sample(&ku, &kv, &net, &up, &vp);
    for (b, r) in back.iter().zip(&rows) {
        for x in 0..3 {
            assert!(close(b[x], r[x], 1e-12), "{b:?} {r:?}");
        }
    }
}

// ---- 5: columns are independent, and a constant stays constant ----

#[test]
fn a_column_is_fitted_on_its_own() {
    let mut random = Random::new(3);
    let (ku, kv) = (knots(2, &[0.5]), knots(2, &[0.25]));
    let (up, vp) = (uneven(7, &mut random), uneven(8, &mut random));
    let rows: Vec<[f64; 3]> = (0..56)
        .map(|_| [random.between(0.0, 1.0), 2.5, random.between(-1.0, 1.0)])
        .collect();
    let net = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    // The constant column is the constant in every control point, bit for bit.
    assert!(column_bits(&net, 1).iter().all(|&b| b == 2.5f64.to_bits()));
    // Column 0 alone gives the same bits as in the three.
    let alone: Vec<[f64; 1]> = rows.iter().map(|r| [r[0]]).collect();
    let single = least_squares_surface_control_points(&ku, &kv, &up, &vp, &alone).unwrap();
    assert_eq!(column_bits(&single, 0), column_bits(&net, 0));
    // And the same input again gives the same bits.
    let again = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    assert_eq!(net, again);
}

// ---- 6: transposing the grid transposes the net ----

#[test]
fn the_fit_does_not_depend_on_which_direction_is_u() {
    let mut random = Random::new(21);
    let (ku, kv) = (knots(3, &[0.5]), knots(2, &[0.3]));
    let (up, vp) = (uneven(9, &mut random), uneven(8, &mut random));
    let rows: Vec<[f64; 3]> = (0..72)
        .map(|_| std::array::from_fn(|_| random.between(-1.0, 1.0)))
        .collect();
    let net = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    let transposed: Vec<[f64; 3]> = (0..8)
        .flat_map(|l| (0..9).map(move |k| (k, l)))
        .map(|(k, l)| rows[k * 8 + l])
        .collect();
    let other = least_squares_surface_control_points(&kv, &ku, &vp, &up, &transposed).unwrap();
    let (nu, nv) = (ku.control_point_count(), kv.control_point_count());
    for i in 0..nu {
        for j in 0..nv {
            for x in 0..3 {
                assert!(close(net[i * nv + j][x], other[j * nu + i][x], 1e-12));
            }
        }
    }
}

// ---- 7: the surface type ----

#[test]
fn the_surface_has_the_net_and_unit_weights() {
    let mut random = Random::new(5);
    let (ku, kv) = (knots(2, &[]), knots(1, &[0.5]));
    let (up, vp) = (even(4), even(5));
    let points: Vec<Point3> = (0..20)
        .map(|_| Point3::new(random.between(0.0, 1.0), random.between(0.0, 1.0), 0.5))
        .collect();
    let rows: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let net = least_squares_surface_control_points(&ku, &kv, &up, &vp, &rows).unwrap();
    let surface = least_squares_surface(ku, kv, &up, &vp, &points).unwrap();
    assert_eq!(surface.control_points().len(), net.len());
    for (p, c) in surface.control_points().iter().zip(&net) {
        assert_eq!([p.x, p.y, p.z].map(f64::to_bits), c.map(f64::to_bits));
    }
    assert!(surface.weights().iter().all(|&w| w == 1.0));
    assert_eq!((surface.u_degree(), surface.v_degree()), (2, 1));
}

// ---- 8: the count of rows, at and either side ----

#[test]
fn the_row_count_must_be_the_product_of_the_parameter_counts() {
    let (ku, kv) = (knots(1, &[]), knots(1, &[]));
    let (up, vp) = ([0.0, 0.5, 1.0], [0.0, 1.0]);
    let row = |n: usize| vec![[0.0]; n];
    assert!(least_squares_surface_control_points(&ku, &kv, &up, &vp, &row(6)).is_ok());
    for found in [5, 7] {
        assert_eq!(
            least_squares_surface_control_points(&ku, &kv, &up, &vp, &row(found)),
            Err(FitError::GridCountMismatch { expected: 6, found })
        );
    }
}

// ---- 9: Schoenberg-Whitney, in each direction, at the limit ----

#[test]
fn a_direction_with_a_function_without_data_is_named() {
    // Degree 1 with a knot at 1/2: three functions. Basis 1 has the support
    // (0, 1); the greedy match gives it the parameter 1/2, and basis 2, whose
    // support is (1/2, 1], needs a parameter above that.
    let (k3, k2) = (knots(1, &[0.5]), knots(1, &[]));
    let ok = |u: &[f64], v: &[f64], ku: &KnotVector, kv: &KnotVector| {
        least_squares_surface_control_points(ku, kv, u, v, &vec![[0.0]; u.len() * v.len()])
    };
    // Exactly as many parameters as functions, one in each support.
    assert!(ok(&[0.0, 0.5, 1.0], &[0.0, 1.0], &k3, &k2).is_ok());
    // Two parameters: basis 1 finds nothing before 1.
    assert_eq!(
        ok(&[0.0, 1.0], &[0.0, 1.0], &k3, &k2),
        Err(FitError::GridParameters {
            direction: Direction::U,
            fault: ParameterFault::SchoenbergWhitney { basis: 1 }
        })
    );
    // Three, but the last two at 1/2: basis 2 needs one above.
    assert_eq!(
        ok(&[0.0, 0.5, 0.5], &[0.0, 1.0], &k3, &k2),
        Err(FitError::GridParameters {
            direction: Direction::U,
            fault: ParameterFault::SchoenbergWhitney { basis: 2 }
        })
    );
    // The same in v.
    assert_eq!(
        ok(&[0.0, 1.0], &[0.0, 1.0], &k2, &k3),
        Err(FitError::GridParameters {
            direction: Direction::V,
            fault: ParameterFault::SchoenbergWhitney { basis: 1 }
        })
    );
    // Both faulty: u is named.
    assert_eq!(
        ok(&[0.0, 1.0], &[0.0, 1.0], &k3, &k3),
        Err(FitError::GridParameters {
            direction: Direction::U,
            fault: ParameterFault::SchoenbergWhitney { basis: 1 }
        })
    );
}

// ---- 10: parameters at the ends of the domain, and just outside ----

#[test]
fn parameters_must_be_in_the_domain_and_sorted() {
    let (ku, kv) = (knots(1, &[]), knots(1, &[]));
    let run = |u: [f64; 2], v: [f64; 2]| {
        least_squares_surface_control_points(&ku, &kv, &u, &v, &[[0.0]; 4])
    };
    assert!(run([0.0, 1.0], [0.0, 1.0]).is_ok());
    let over = 1.0f64.next_up();
    let under = 0.0f64.next_down();
    let fault = |direction, fault| Err(FitError::GridParameters { direction, fault });
    assert_eq!(
        run([0.0, over], [0.0, 1.0]),
        fault(
            Direction::U,
            ParameterFault::OutOfDomain {
                index: 1,
                parameter: over
            }
        )
    );
    assert_eq!(
        run([0.0, 1.0], [under, 1.0]),
        fault(
            Direction::V,
            ParameterFault::OutOfDomain {
                index: 0,
                parameter: under
            }
        )
    );
    assert!(matches!(
        run([0.0, f64::NAN], [0.0, 1.0]),
        Err(FitError::GridParameters {
            direction: Direction::U,
            fault: ParameterFault::OutOfDomain { index: 1, .. }
        })
    ));
    // Equal is sorted; smaller is not. (Three parameters, so rows match.)
    let k = knots(1, &[]);
    let three =
        |u: [f64; 3]| least_squares_surface_control_points(&k, &k, &u, &[0.0, 1.0], &[[0.0]; 6]);
    assert!(three([0.0, 0.5, 0.5]).is_ok());
    assert_eq!(
        three([0.0, 0.5, 0.5f64.next_down()]),
        fault(Direction::U, ParameterFault::NotSorted { index: 2 })
    );
}

// ---- 11: the order of the checks ----

#[test]
fn errors_come_in_the_documented_order() {
    let (ku, kv) = (knots(1, &[]), knots(1, &[]));
    let (bad_u, bad_v) = ([0.0, 2.0], [0.0, 3.0]);
    let mut rows = vec![[0.0]; 4];
    rows[3] = [f64::INFINITY];
    // Count first, then the point, then u, then v.
    assert_eq!(
        least_squares_surface_control_points(&ku, &kv, &bad_u, &bad_v, &rows[..3]),
        Err(FitError::GridCountMismatch {
            expected: 4,
            found: 3
        })
    );
    assert_eq!(
        least_squares_surface_control_points(&ku, &kv, &bad_u, &bad_v, &rows),
        Err(FitError::NonFinitePoint { index: 3 })
    );
    // Of two, the first.
    rows[1] = [f64::NAN];
    assert_eq!(
        least_squares_surface_control_points(&ku, &kv, &bad_u, &bad_v, &rows),
        Err(FitError::NonFinitePoint { index: 1 })
    );
    rows[1] = [0.0];
    rows[3] = [0.0];
    assert!(matches!(
        least_squares_surface_control_points(&ku, &kv, &bad_u, &bad_v, &rows),
        Err(FitError::GridParameters {
            direction: Direction::U,
            ..
        })
    ));
    assert!(matches!(
        least_squares_surface_control_points(&ku, &kv, &[0.0, 1.0], &bad_v, &rows),
        Err(FitError::GridParameters {
            direction: Direction::V,
            ..
        })
    ));
    // No parameters at all, with no rows to match: no function has data.
    for (u, v, direction) in [
        (&[][..], &[0.0, 1.0][..], Direction::U),
        (&[0.0, 1.0], &[], Direction::V),
        (&[], &[], Direction::U),
    ] {
        assert_eq!(
            least_squares_surface_control_points::<1>(&ku, &kv, u, v, &[]),
            Err(FitError::GridParameters {
                direction,
                fault: ParameterFault::SchoenbergWhitney { basis: 0 }
            })
        );
    }
}

// ---- 12: nearly equal parameters ----

#[test]
fn nearly_equal_parameters_are_reported_with_their_direction() {
    // Degree 2 with a knot at 1/2 has four functions, and the four parameters
    // 0, 1/2, 1/2 + 1e-13, 1 give each one its own. But the two close rows
    // of the matrix are almost equal, so one control point is barely
    // determined. The pivot is column 2: columns 0 and 3 are fixed by the
    // rows at 0 and 1, column 1 by the row at 1/2, and what is left for the
    // third is the difference of the two close rows.
    let close_pair = [0.0, 0.5, 0.5 + 1e-13, 1.0];
    let result = least_squares_surface_control_points(
        &knots(1, &[]),
        &knots(2, &[0.5]),
        &[0.0, 1.0],
        &close_pair,
        &[[0.0]; 8],
    );
    let Err(FitError::GridParameters {
        direction: Direction::V,
        fault: ParameterFault::RankDeficient { ratio, column },
    }) = result
    else {
        panic!("{result:?}");
    };
    assert!(ratio < RANK_RATIO_MIN);
    assert_eq!(column, 2);
    // The same parameters in u are named U, and 1e-3 apart is fine.
    let result = least_squares_surface_control_points(
        &knots(2, &[0.5]),
        &knots(1, &[]),
        &close_pair,
        &[0.0, 1.0],
        &[[0.0]; 8],
    );
    assert!(matches!(
        result,
        Err(FitError::GridParameters {
            direction: Direction::U,
            ..
        })
    ));
    let apart = [0.0, 0.5, 0.5 + 1e-3, 1.0];
    assert!(
        least_squares_surface_control_points(
            &knots(1, &[]),
            &knots(2, &[0.5]),
            &[0.0, 1.0],
            &apart,
            &[[0.0]; 8]
        )
        .is_ok()
    );
}
