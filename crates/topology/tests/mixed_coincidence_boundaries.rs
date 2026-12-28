//! Coincidence with mixed tolerances (docs/plan.md T2, part 2) at its
//! boundaries and in its cost. Written before the code, through the public API
//! only.
//!
//! The rule under test (spec, "Coincidence with mixed tolerances"):
//!
//! - a vertex's effective tolerance is `max(session, stored)`; a stored value
//!   at or below the session's acts as the session's, bit for bit;
//! - a pair is coincident iff `d < max(r_a, r_b)` (strict: exactly at the
//!   larger value is apart);
//! - vertices at one position with different effective tolerances are both
//!   kept; with equal effective tolerances they merge into the first stored;
//! - `CoincidenceNotTransitive` names the first vertex, loosest first and ties
//!   in storage order, whose coincident neighbours are not all coincident with
//!   each other.
//!
//! The gadget that makes a pair observable. `P` is at `p_x` with effective
//! tolerance `r_P`, `Q` is at `p_x + d` with `r_Q`, and a tight `W` (the
//! session's tolerance) is at `p_x - r_P / 2`. Then `W` and `P` are
//! coincident (`r_P / 2 < max(s, r_P)`), `W` and `Q` are apart (their gap is
//! `d + r_P / 2`, which is at least `max(s, r_Q)` whenever `d` is near
//! `max(r_P, r_Q)`), so `P` has two neighbours that are not coincident with
//! each other exactly when `P` and `Q` are coincident: the body is a fault
//! naming `P` iff `d < max(r_P, r_Q)`. `Q` and `W` each have one neighbour at
//! most, so neither can be named. The session is `s = 2^-17`, so every
//! tolerance used (`s`, `2s`, `4s`, `10s`) and every offset is an exact binary
//! fraction, and every distance below is computed without rounding. Where the
//! offset is large (`2^30 s = 8192`), the unit step is `2^-39`, the spacing of
//! f64 just below `2^14`, so the neighbours of the limit are exact positions.
//!
//! Oracles are the inequalities above, written in the tests; none calls
//! `validate` to learn what it should answer. The ordering is checked on the
//! three-vertex gadget in all six storage orders.
//!
//! Mutations these tests must catch, and the test that catches each:
//! - the smaller or the sum of the two tolerances instead of the larger:
//!   `the_gadget_at_the_threshold_*` (the sum doubles the threshold);
//! - `<=` for `<`: the `d == max` rows;
//! - the stored value read as given, not `max(session, stored)`:
//!   `stored_values_at_or_below_the_session_act_as_none`;
//! - only the first or only the second vertex's tolerance read: every
//!   `P loose` / `Q loose` row, in both storage orders;
//! - a grid cell width from the session, not the loosest vertex: the
//!   `across_grid_cells` tests;
//! - two same-position vertices merged although their tolerances differ:
//!   `same_position_with_different_tolerances_are_both_kept`;
//! - the named vertex taken in storage order, or the tight one: the `naming_*`
//!   tests;
//! - a quadratic cost for a mutually coincident cluster: `speed_*`.

use crate::growth::{SIZES, assert_quadratic};
use geometry::{Frame, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, Entity, Fault, Handle, IdSource, ValidationError, Vertex};
use std::sync::Arc;
use std::time::{Duration, Instant};

/// The session's linear tolerance: `2^-17`, exactly (bits `0x3ee0...`).
const S_BITS: u64 = 0x3ee0_0000_0000_0000;

fn s() -> f64 {
    f64::from_bits(S_BITS)
}

fn prev(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}
fn next(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

fn sess() -> Tolerance {
    session(s())
}

/// The effective tolerance of a vertex: the larger of the session's and the
/// stored value.
fn eff(stored: Option<f64>) -> f64 {
    stored.map_or(s(), |x| x.max(s()))
}

fn plane() -> Arc<Plane> {
    let t = Tolerance::default();
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t).unwrap();
    let side = ParameterRange::new(-1.0, 1.0).unwrap();
    Arc::new(Plane::new(frame, side, side, t).unwrap())
}

/// A vertex to build: its position on the x axis (with `y` and `z` as
/// given) and its stored tolerance.
#[derive(Clone, Copy)]
struct V {
    at: [f64; 3],
    stored: Option<f64>,
}

fn on_axis(x: f64, stored: Option<f64>) -> V {
    V {
        at: [x, 0.0, 0.0],
        stored,
    }
}

/// A body with a lone vertex in a shell of its own at each point, in this
/// storage order, with the stored tolerances set. Returns the handles in the
/// same order.
fn build(vertices: &[V]) -> (Body, Vec<Handle<Vertex>>) {
    let mut body = Body::new(IdSource::new());
    let plane = plane();
    for v in vertices {
        body.make_vertex_face_shell(Point3::new(v.at[0], v.at[1], v.at[2]), plane.clone())
            .unwrap();
    }
    let handles: Vec<_> = body.vertices().iter().map(|(h, _)| h).collect();
    assert_eq!(handles.len(), vertices.len());
    for (h, v) in handles.iter().zip(vertices) {
        if let Some(x) = v.stored {
            body.set_vertex_tolerance(*h, Some(x)).unwrap();
        }
    }
    (body, handles)
}

fn not_transitive(at: Handle<Vertex>) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault: Fault::CoincidenceNotTransitive,
        entity: Entity::Vertex(at),
    })
}

// ------------------------------------------------------------------ gadget

#[derive(Clone, Copy, PartialEq, Debug)]
enum Who {
    W,
    P,
    Q,
}

const ORDERS: [[Who; 3]; 6] = [
    [Who::W, Who::P, Who::Q],
    [Who::W, Who::Q, Who::P],
    [Who::P, Who::W, Who::Q],
    [Who::P, Who::Q, Who::W],
    [Who::Q, Who::W, Who::P],
    [Who::Q, Who::P, Who::W],
];

/// Builds the gadget with `P` at `p_x` and `Q` at `q_x`, in the storage order
/// given, and returns it with `P`'s handle.
fn gadget(
    rp: Option<f64>,
    rq: Option<f64>,
    p_x: f64,
    q_x: f64,
    order: [Who; 3],
) -> (Body, Handle<Vertex>) {
    let w_x = p_x - eff(rp) / 2.0;
    let list: Vec<V> = order
        .iter()
        .map(|who| match who {
            Who::W => on_axis(w_x, None),
            Who::P => on_axis(p_x, rp),
            Who::Q => on_axis(q_x, rq),
        })
        .collect();
    let (body, handles) = build(&list);
    let p = order.iter().position(|w| *w == Who::P).unwrap();
    (body, handles[p])
}

/// The expected answer: a fault naming `P` iff `d < max(r_P, r_Q)`.
fn expected(
    rp: Option<f64>,
    rq: Option<f64>,
    d: f64,
    p: Handle<Vertex>,
) -> Result<(), ValidationError> {
    if d < eff(rp).max(eff(rq)) {
        not_transitive(p)
    } else {
        Ok(())
    }
}

/// Configurations of (`r_P`, `r_Q`): P loose, Q loose, both the session's
/// (`None`), both loose and equal, and both loose and different.
fn configs() -> Vec<(Option<f64>, Option<f64>)> {
    let s = s();
    vec![
        (Some(4.0 * s), None),
        (None, Some(4.0 * s)),
        (None, None),
        (Some(4.0 * s), Some(4.0 * s)),
        (Some(2.0 * s), Some(4.0 * s)),
        (Some(4.0 * s), Some(2.0 * s)),
        (Some(10.0 * s), None),
        (None, Some(10.0 * s)),
    ]
}

#[test]
fn the_gadget_at_the_threshold_is_a_fault_under_it_and_ok_at_and_over_it() {
    let t = sess();
    for (rp, rq) in configs() {
        let max = eff(rp).max(eff(rq));
        let mut faulted = 0;
        for d in [prev(max), max, next(max)] {
            for order in ORDERS {
                let (body, p) = gadget(rp, rq, 0.0, d, order);
                let want = expected(rp, rq, d, p);
                assert_eq!(
                    body.validate_structure(t),
                    want,
                    "rp {rp:?} rq {rq:?} d {d:e} order {order:?}"
                );
                if want.is_err() {
                    faulted += 1;
                }
            }
        }
        // Only d = prev(max) is a fault, in all six storage orders.
        assert_eq!(faulted, 6, "rp {rp:?} rq {rq:?}");
    }
}

#[test]
fn the_threshold_is_the_larger_tolerance_not_the_sum_nor_the_smaller() {
    let t = sess();
    let s = s();
    // P at 4s, Q at 2s: the larger is 4s. The sum is 6s, the smaller 2s.
    let (rp, rq) = (Some(4.0 * s), Some(2.0 * s));
    for order in ORDERS {
        // Over the larger, under the sum: apart.
        let (body, _) = gadget(rp, rq, 0.0, 5.0 * s, order);
        assert_eq!(body.validate_structure(t), Ok(()), "{order:?}");
        // Over the smaller, under the larger: coincident.
        let (body, p) = gadget(rp, rq, 0.0, 3.0 * s, order);
        assert_eq!(body.validate_structure(t), not_transitive(p), "{order:?}");
    }
}

#[test]
fn stored_values_at_or_below_the_session_act_as_none() {
    let t = sess();
    let s = s();
    // A pair exactly s apart: apart for None, Some(s) and Some(prev(s));
    // coincident with Some(next(s)). On P and on Q.
    for order in ORDERS {
        for (rp, rq, coincident) in [
            (None, None, false),
            (Some(s), None, false),
            (Some(prev(s)), None, false),
            (Some(next(s)), None, true),
            (None, Some(s), false),
            (None, Some(prev(s)), false),
            (None, Some(next(s)), true),
            (Some(prev(s)), Some(s), false),
            (Some(next(s)), Some(s), true),
        ] {
            let (body, p) = gadget(rp, rq, 0.0, s, order);
            let want = if coincident {
                not_transitive(p)
            } else {
                Ok(())
            };
            assert_eq!(body.validate_structure(t), want, "{rp:?} {rq:?} {order:?}");
        }
    }
}

#[test]
fn a_stored_value_below_the_session_is_no_tighter_than_the_session() {
    // Some(prev(s)) must not make a pair at distance prev(s) coincident
    // "less": the pair at prev(s) is coincident for every storing of it,
    // because the session's s is the floor.
    let t = sess();
    let s = s();
    for (rp, rq) in [(None, None), (Some(prev(s)), None), (Some(5e-324), None)] {
        for order in ORDERS {
            let (body, p) = gadget(rp, rq, 0.0, prev(s), order);
            assert_eq!(body.validate_structure(t), not_transitive(p), "{rp:?}");
        }
    }
}

#[test]
fn a_loose_vertex_at_exactly_the_growth_limit_is_used_at_that_value() {
    // The default session 1e-5, whose limit is the literal 1e-4. The gadget
    // is built at the origin, so d is exact.
    let t = Tolerance::default();
    let limit = t.max_entity_linear();
    assert_eq!(limit.to_bits(), 1e-4_f64.to_bits());
    for (rp, rq) in [
        (Some(limit), None),
        (None, Some(limit)),
        (Some(limit), Some(limit)),
    ] {
        for d in [prev(limit), limit, next(limit)] {
            for order in ORDERS {
                let w_x = -eff_with(t, rp) / 2.0;
                let list: Vec<V> = order
                    .iter()
                    .map(|who| match who {
                        Who::W => on_axis(w_x, None),
                        Who::P => on_axis(0.0, rp),
                        Who::Q => on_axis(d, rq),
                    })
                    .collect();
                let (body, handles) = build(&list);
                let p = handles[order.iter().position(|w| *w == Who::P).unwrap()];
                // The limit is allowed, so the only fault possible is the
                // coincidence one.
                let want = if d < limit { not_transitive(p) } else { Ok(()) };
                assert_eq!(body.validate_structure(t), want, "{rp:?} {rq:?} {d:e}");
            }
        }
    }
}

fn eff_with(t: Tolerance, stored: Option<f64>) -> f64 {
    stored.map_or(t.linear(), |x| x.max(t.linear()))
}

// ------------------------------------------------------- across grid cells

/// With `r = 10 s` on one vertex, the pair at one unit under `10 s` is found
/// wherever the pair falls in the grid: the offsets step through one whole
/// cell (`20 s`, in steps of `s`), near 0 and near `2^30 s`. At the large
/// offset the unit is `2^-39`, the spacing of f64 there.
fn across_cells(base: f64, unit: f64, offsets: usize) {
    let t = sess();
    let s = s();
    let limit = 10.0 * s;
    assert_eq!(limit.to_bits(), t.max_entity_linear().to_bits());
    for j in 0..offsets {
        let p_x = base + j as f64 * s;
        for (rp, rq) in [(Some(limit), None), (None, Some(limit))] {
            for (d, fault) in [(limit - unit, true), (limit, false), (limit + unit, false)] {
                for order in [[Who::W, Who::P, Who::Q], [Who::Q, Who::P, Who::W]] {
                    let q_x = p_x + d;
                    // The offsets are exact: the gap is the d that was meant.
                    assert_eq!((q_x - p_x).to_bits(), d.to_bits());
                    let (body, p) = gadget(rp, rq, p_x, q_x, order);
                    let want = if fault { not_transitive(p) } else { Ok(()) };
                    assert_eq!(
                        body.validate_structure(t),
                        want,
                        "p_x {p_x:e} d {d:e} {rp:?} {rq:?} {order:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_ten_s_pair_is_found_across_grid_cells_near_the_origin() {
    // One unit is the f64 spacing at 10 s: use 2^-39, which is exact here too
    // (10 s = 5 * 2^-16 is a multiple of it).
    across_cells(0.0, 2.0_f64.powi(-39), 20);
    // And with a smaller unit, since there is no rounding near 0.
    across_cells(0.0, 2.0_f64.powi(-60), 20);
}

#[test]
fn a_ten_s_pair_is_found_across_grid_cells_near_large_coordinates() {
    // 2^30 s = 8192: the spacing of f64 below 2^14 is 2^-39.
    let big = 2.0_f64.powi(30) * s();
    assert_eq!(big, 8192.0);
    assert_eq!(f64::from_bits(big.to_bits() + 1) - big, 2.0_f64.powi(-39));
    across_cells(big, 2.0_f64.powi(-39), 20);
}

// ------------------------------------------------------- same position

#[test]
fn same_position_with_different_tolerances_are_both_kept() {
    // P1 (session) and P2 (4 s) at the origin; X and Y 3 s away on either
    // side. P2 reaches both (3 s < 4 s), they are 6 s apart: P2 is a bad
    // middle. P1 reaches only P2. If P2 were merged into P1, nothing would be
    // named. Every storage order, P2 named.
    let t = sess();
    let s = s();
    let make = |order: &[usize]| {
        let all = [
            on_axis(0.0, None),          // 0: P1
            on_axis(0.0, Some(4.0 * s)), // 1: P2
            on_axis(3.0 * s, None),      // 2: X
            on_axis(-3.0 * s, None),     // 3: Y
        ];
        let list: Vec<V> = order.iter().map(|&k| all[k]).collect();
        let (body, handles) = build(&list);
        let p2 = handles[order.iter().position(|&k| k == 1).unwrap()];
        (body, p2)
    };
    for order in [
        [0, 1, 2, 3],
        [1, 0, 2, 3],
        [2, 3, 0, 1],
        [2, 3, 1, 0],
        [2, 1, 0, 3],
        [3, 0, 1, 2],
    ] {
        let (body, p2) = make(&order);
        assert_eq!(body.validate_structure(t), not_transitive(p2), "{order:?}");
    }
}

#[test]
fn same_position_with_the_same_effective_tolerance_merges_and_the_first_is_named() {
    // None, Some(s) and Some(prev(s)) are one key. X and Y are s/2 on either
    // side (exactly s apart: apart), so the merged vertex is a bad middle;
    // the first stored of them is the one named.
    let t = sess();
    let s = s();
    for stored in [Some(s), Some(prev(s))] {
        for none_first in [true, false] {
            let a = on_axis(0.0, None);
            let b = on_axis(0.0, stored);
            let (first, second) = if none_first { (a, b) } else { (b, a) };
            let list = [
                first,
                second,
                on_axis(s / 2.0, None),
                on_axis(-s / 2.0, None),
            ];
            let (body, h) = build(&list);
            assert_eq!(
                body.validate_structure(t),
                not_transitive(h[0]),
                "{stored:?} none_first {none_first}"
            );
            // And with the pair stored after X and Y.
            let list = [
                on_axis(s / 2.0, None),
                on_axis(-s / 2.0, None),
                first,
                second,
            ];
            let (body, h) = build(&list);
            assert_eq!(
                body.validate_structure(t),
                not_transitive(h[2]),
                "{stored:?} none_first {none_first}, after"
            );
        }
    }
}

// ------------------------------------------------------- naming

/// A bad middle `M` at `cx` with stored tolerance `stored`, and a tight
/// neighbour on each side at 3/4 of its effective tolerance: the neighbours
/// reach `M` but are 3/2 of it apart from each other, so `M` alone is bad.
/// In storage order: neighbour, `M`, neighbour.
fn group(cx: f64, stored: Option<f64>) -> [V; 3] {
    let reach = 0.75 * eff(stored);
    [
        on_axis(cx - reach, None),
        on_axis(cx, stored),
        on_axis(cx + reach, None),
    ]
}

/// Which of two groups is named, for the group tolerances given and the
/// group stored first: the looser; the first stored on a tie. Returns `true`
/// if the first-stored group's middle is named.
fn first_is_named(first: Option<f64>, second: Option<f64>) -> bool {
    eff(first) >= eff(second)
}

#[test]
fn naming_follows_loosest_first_and_then_storage_order() {
    let t = sess();
    let s = s();
    let cases = [
        (Some(4.0 * s), Some(4.0 * s)), // equal: first stored
        (None, Some(s)),                // equal effective: first stored
        (None, Some(prev(s))),
        (Some(s), None),
        (None, Some(4.0 * s)),          // looser, stored later
        (Some(4.0 * s), Some(2.0 * s)), // looser, stored first
        (Some(next(s)), None),          // one ulp looser
        (None, Some(next(s))),
    ];
    for (ra, rb) in cases {
        for a_first in [true, false] {
            let (ga, gb) = (group(0.0, ra), group(1.0, rb));
            let (list, a_at): (Vec<V>, usize) = if a_first {
                (ga.iter().chain(gb.iter()).copied().collect(), 1)
            } else {
                (gb.iter().chain(ga.iter()).copied().collect(), 4)
            };
            let b_at = if a_first { 4 } else { 1 };
            let (body, h) = build(&list);
            let named_a = if a_first {
                first_is_named(ra, rb)
            } else {
                // `a` is stored second: named only if strictly looser.
                eff(ra) > eff(rb)
            };
            let want = not_transitive(if named_a { h[a_at] } else { h[b_at] });
            assert_eq!(
                body.validate_structure(t),
                want,
                "ra {ra:?} rb {rb:?} a_first {a_first}"
            );
        }
    }
}

#[test]
fn naming_a_single_group_is_the_middle_whatever_its_tolerance() {
    let t = sess();
    let s = s();
    for stored in [None, Some(s), Some(next(s)), Some(2.0 * s), Some(10.0 * s)] {
        let (body, h) = build(&group(0.0, stored));
        assert_eq!(
            body.validate_structure(t),
            not_transitive(h[1]),
            "{stored:?}"
        );
    }
}

// ------------------------------------------------------- speed

struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// `n` vertices in a box `s / 2` on a side, each with a stored tolerance in
/// `[s, 10 s]`. Every pair is within `sqrt(3) s / 2 < s`, so the group is
/// mutually coincident at any of the tolerances and the body is valid.
fn cluster(n: usize) -> Body {
    let t = Tolerance::default();
    let s = t.linear();
    let limit = t.max_entity_linear();
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let list: Vec<V> = (0..n)
        .map(|_| {
            let r = (s * (1.0 + 9.0 * random.unit())).min(limit);
            V {
                at: [
                    random.unit() * s / 2.0,
                    random.unit() * s / 2.0,
                    random.unit() * s / 2.0,
                ],
                stored: Some(r),
            }
        })
        .collect();
    build(&list).0
}

fn time_to_validate(body: &Body, t: Tolerance) -> Duration {
    let start = Instant::now();
    assert_eq!(body.validate_structure(t), Ok(()));
    start.elapsed()
}

#[test]
fn speed_a_mutually_coincident_cluster_is_not_worse_than_quadratic_by_much() {
    // The pairs of the cluster are n^2 / 2. A cubic check, or a rescan per
    // vertex, costs another factor of the vertex count.
    let t = Tolerance::default();
    let [small, large] = SIZES.map(cluster);
    assert_quadratic(
        || time_to_validate(&small, t),
        || time_to_validate(&large, t),
    );
}

#[test]
fn speed_a_lattice_of_tight_vertices_with_one_loose_vertex_nearby() {
    // 1000 tight vertices on a lattice spaced exactly s apart (apart: strict),
    // so no pair is coincident, and one 10 s vertex 10.5 s from the nearest
    // of them (apart too). The grid widens to 20 s cells, so all of the
    // lattice shares a cell: about n^2 / 2 candidate pairs, none coincident.
    // Generous: a few seconds in debug.
    let t = sess();
    let s = s();
    let mut list = Vec::new();
    for i in 0..10 {
        for j in 0..10 {
            for k in 0..10 {
                list.push(V {
                    at: [i as f64 * s, j as f64 * s, k as f64 * s],
                    stored: None,
                });
            }
        }
    }
    list.push(on_axis(-10.5 * s, Some(10.0 * s)));
    let (body, _) = build(&list);
    let start = Instant::now();
    assert_eq!(body.validate_structure(t), Ok(()));
    let elapsed = start.elapsed();
    assert!(elapsed < Duration::from_secs(10), "took {elapsed:?}");
}
