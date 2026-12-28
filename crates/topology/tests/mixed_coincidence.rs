//! Vertex coincidence with mixed stored tolerances (T2 part 2), through the
//! public API only. Written before the code.
//!
//! The rule: a vertex's effective linear tolerance `r` is the session's, or
//! its stored value when that is strictly larger. A pair of vertices is
//! coincident when their distance is strictly under the larger of the two `r`
//! (a pair exactly at it is apart). A vertex is a fault when two of its
//! coincident neighbours are not coincident with each other. The fault names
//! the first such vertex by `r` descending, then storage order.
//!
//! The oracle (`oracle`, below) never calls `validate`. Sessions are powers
//! of two, `s = 2^e`, and every position and every stored tolerance is an
//! integer number of `u = s / 16`, so a position is exact in `f64` and the
//! squared distance and the squared `r` are integers: they are compared in
//! `i128`, with no rounding anywhere. A stored value in `(s, 10 s]` is
//! `n * u` for `n` in `17..=160`; `Some(s)` and `Some(prev(s))` are
//! effectively `16 u`.
//!
//! Hand-worked cases, in units of `u` (so `s` is 16):
//!
//! - ends 0 and 16, middle 8, all tight: the middle is coincident with both
//!   ends (8 < 16), the ends are 16 apart, not under 16: a fault at the
//!   middle. With one end at 17 or more, `max(17, 16) = 17 > 16`, so the
//!   ends coincide and the body is valid.
//! - a vertex at 0 stored as 32, tight vertices at -20 and 20: it reaches
//!   both (20 < 32), they are 40 apart (not under 16): a fault at it, wherever
//!   it is stored.
//!
//! The thresholds to the last float are in `mixed_coincidence_boundaries.rs`.

use geometry::{Frame, ParameterRange, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, Entity, Fault, Handle, IdSource, ValidationError, Vertex};
use std::sync::Arc;
use std::time::{Duration, Instant};
use test_bodies::{block, world};

const ANGULAR: f64 = 1e-11;

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, ANGULAR).unwrap()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let t = Tolerance::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let side = ParameterRange::new(-1.0, 1.0).unwrap();
    Arc::new(Plane::new(frame, side, side, t).unwrap())
}

/// A body with a lone vertex in a shell of its own at each point, with the
/// stored tolerances given (`None` leaves the vertex with none).
fn scatter(points: &[Point3], stored: &[Option<f64>]) -> Body {
    assert_eq!(points.len(), stored.len());
    let mut body = Body::new(IdSource::new());
    for &point in points {
        body.make_vertex_face_shell(point, plane()).unwrap();
    }
    for (v, &value) in handles(&body).into_iter().zip(stored) {
        body.set_vertex_tolerance(v, value).unwrap();
    }
    body
}

fn handles(body: &Body) -> Vec<Handle<Vertex>> {
    body.vertices().iter().map(|(h, _)| h).collect()
}

fn fault_at(vertex: Handle<Vertex>) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault: Fault::CoincidenceNotTransitive,
        entity: Entity::Vertex(vertex),
    })
}

// ------------------------------------------------------------------ oracle

/// One vertex of a case, in units of `u`.
#[derive(Clone, Copy, Debug)]
struct Spec {
    at: [i64; 3],
    stored: Stored,
}

/// What is stored on a vertex.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stored {
    None,
    /// `Some(s)`.
    Session,
    /// `Some(prev(s))`.
    BelowSession,
    /// `Some(n * u)` with `n` in `17..=160`.
    Units(i64),
}

impl Stored {
    /// The effective tolerance in units of `u`.
    fn r(self) -> i128 {
        match self {
            Stored::None | Stored::Session | Stored::BelowSession => 16,
            Stored::Units(n) => {
                assert!((17..=160).contains(&n));
                i128::from(n)
            }
        }
    }

    fn value(self, s: f64) -> Option<f64> {
        match self {
            Stored::None => None,
            Stored::Session => Some(s),
            Stored::BelowSession => Some(s.next_down()),
            Stored::Units(n) => Some(n as f64 * (s / 16.0)),
        }
    }
}

fn spec(x: i64, y: i64, z: i64, stored: Stored) -> Spec {
    Spec {
        at: [x, y, z],
        stored,
    }
}

fn coincident(a: &Spec, b: &Spec) -> bool {
    let d2: i128 = (0..3)
        .map(|k| {
            let d = i128::from(a.at[k] - b.at[k]);
            d * d
        })
        .sum();
    let r = a.stored.r().max(b.stored.r());
    d2 < r * r
}

/// The bad middles: the vertices with two coincident neighbours that are not
/// coincident with each other. Brute force over all triples.
fn bad_middles(case: &[Spec]) -> Vec<usize> {
    let mut bad = Vec::new();
    for j in 0..case.len() {
        let near: Vec<usize> = (0..case.len())
            .filter(|&i| i != j && coincident(&case[i], &case[j]))
            .collect();
        let faulty = near.iter().any(|&i| {
            near.iter()
                .any(|&k| i != k && !coincident(&case[i], &case[k]))
        });
        if faulty {
            bad.push(j);
        }
    }
    bad
}

/// The vertex the check must name: the first bad middle by effective `r`
/// descending, then storage index.
fn oracle(case: &[Spec]) -> Option<usize> {
    bad_middles(case)
        .into_iter()
        .min_by_key(|&j| (-case[j].stored.r(), j))
}

/// The positions as floats: `(offset + at) * u`, exact.
fn points(case: &[Spec], u: f64, offset: [i64; 3]) -> Vec<Point3> {
    let c = |at: i64, o: i64| (o + at) as f64 * u;
    case.iter()
        .map(|p| {
            Point3::new(
                c(p.at[0], offset[0]),
                c(p.at[1], offset[1]),
                c(p.at[2], offset[2]),
            )
        })
        .collect()
}

fn build(case: &[Spec], exponent: i32, offset: [i64; 3]) -> (Body, Tolerance) {
    let s = 2f64.powi(exponent);
    let stored: Vec<Option<f64>> = case.iter().map(|p| p.stored.value(s)).collect();
    let body = scatter(&points(case, s / 16.0, offset), &stored);
    (body, session(s))
}

/// The storage index the check names, `None` for a pass. Anything else fails.
fn named(body: &Body, result: Result<(), ValidationError>) -> Option<usize> {
    match result {
        Ok(()) => None,
        Err(ValidationError {
            fault: Fault::CoincidenceNotTransitive,
            entity: Entity::Vertex(v),
        }) => Some(handles(body).iter().position(|&h| h == v).unwrap()),
        Err(other) => panic!("unexpected {other:?}"),
    }
}

fn check_against_oracle(case: &[Spec], exponent: i32, offset: [i64; 3], note: &str) {
    let expected = oracle(case);
    let (body, t) = build(case, exponent, offset);
    assert_eq!(
        named(&body, body.validate_structure(t)),
        expected,
        "validate_structure {note} 2^{exponent} {offset:?} {case:?}"
    );
    assert_eq!(
        named(&body, body.validate(t)),
        expected,
        "validate {note} 2^{exponent} {offset:?} {case:?}"
    );
}

// ------------------------------------------------------------------ random

struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }

    fn range(&mut self, low: i64, high: i64) -> i64 {
        low + i64::try_from(self.below(u64::try_from(high - low + 1).unwrap())).unwrap()
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn random_stored(random: &mut Random, loose: bool) -> Stored {
    match random.below(10) {
        0..=2 => Stored::None,
        3 => Stored::Session,
        4 => Stored::BelowSession,
        _ if !loose => Stored::None,
        5..=7 => Stored::Units(random.range(17, 40)),
        8 => Stored::Units(random.range(17, 160)),
        _ => Stored::Units(*[17, 24, 32, 160].get(random.below(4) as usize).unwrap()),
    }
}

/// A cluster a few tolerances across, in several shapes: copies of earlier
/// points, points a distance that is a threshold away along an axis (the
/// tolerances in units, and one either side), and scattered ones.
fn random_case(random: &mut Random, loose: bool) -> Vec<Spec> {
    let count = 2 + usize::try_from(random.below(10)).unwrap();
    let mut case: Vec<Spec> = Vec::new();
    while case.len() < count {
        let stored = random_stored(random, loose);
        let at = match (case.is_empty(), random.below(10)) {
            (false, 0..=1) => case[random.below(case.len() as u64) as usize].at,
            (false, 2..=5) => {
                let from = case[random.below(case.len() as u64) as usize].at;
                let gap = *[8, 15, 16, 17, 20, 24, 31, 32, 33, 48]
                    .get(random.below(10) as usize)
                    .unwrap();
                let axis = random.below(3) as usize;
                let mut at = from;
                at[axis] += if random.below(2) == 0 { gap } else { -gap };
                at
            }
            _ => [
                random.range(-40, 40),
                random.range(-40, 40),
                random.range(-40, 40),
            ],
        };
        case.push(Spec { at, stored });
    }
    case
}

fn cases() -> usize {
    if cfg!(debug_assertions) {
        2_000
    } else {
        20_000
    }
}

// The check agrees with the brute-force oracle on a seeded corpus, with
// stored values None, Some(s), Some(prev(s)) and values in (s, 10 s].
#[test]
fn agrees_with_the_oracle_on_random_clusters() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let (mut faults, mut loose_faults) = (0, 0);
    for case_number in 0..cases() {
        let case = random_case(&mut random, true);
        let exponent = -30 + i32::try_from(case_number % 41).unwrap();
        let expected = oracle(&case);
        faults += usize::from(expected.is_some());
        if let Some(j) = expected {
            loose_faults += usize::from(case[j].stored.r() > 16);
        }
        check_against_oracle(&case, exponent, [0, 0, 0], &format!("case {case_number}"));
    }
    // Enough of each answer, and enough faults named at a loose vertex, for
    // the comparison to mean something.
    assert!(
        faults > cases() / 10 && faults < cases() * 9 / 10,
        "{faults}"
    );
    assert!(loose_faults > cases() / 50, "{loose_faults}");
}

// (a) With no stored values, or only values at or below the session's, the
// answer is the old one: the first vertex in storage order, by the exact
// comparison at the session's tolerance.
#[test]
fn without_loose_values_the_answer_is_the_old_storage_order_one() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    let mut faults = 0;
    for case_number in 0..cases() {
        let case = random_case(&mut random, false);
        let exponent = -30 + i32::try_from(case_number % 41).unwrap();
        let s = 2f64.powi(exponent);
        let (body, t) = build(&case, exponent, [0, 0, 0]);
        let expected = old_first_bad(&points(&case, s / 16.0, [0, 0, 0]), t);
        faults += usize::from(expected.is_some());
        assert_eq!(
            named(&body, body.validate_structure(t)),
            expected,
            "case {case_number} 2^{exponent} {case:?}"
        );
        assert_eq!(oracle(&case), expected, "the oracle, case {case_number}");
    }
    assert!(faults > cases() / 40, "{faults}");
}

/// The check before stored values were read, on the points in storage order:
/// the first vertex whose coincident neighbours are not all coincident with
/// each other, at the session's tolerance.
fn old_first_bad(points: &[Point3], t: Tolerance) -> Option<usize> {
    let c = |a: usize, b: usize| points[a].coincides_with(points[b], t);
    (0..points.len()).find(|&j| {
        let near: Vec<usize> = (0..points.len()).filter(|&i| i != j && c(i, j)).collect();
        near.iter()
            .any(|&a| near.iter().any(|&b| a != b && !c(a, b)))
    })
}

// (a) again, with stored values that are random floats at or below the
// session's, on the default session and positions that are not on a lattice.
#[test]
fn values_at_or_below_the_session_leave_every_answer_as_it_was() {
    let t = Tolerance::default();
    let s = t.linear();
    let mut random = Random(0x1234_5678_9abc_def1);
    let (mut faults, mut passes) = (0, 0);
    for case_number in 0..cases() / 4 {
        let count = 3 + random.below(8) as usize;
        let mut pts: Vec<Point3> = Vec::new();
        while pts.len() < count {
            let step = s * (0.2 + 1.0 * random.unit());
            let axis = [
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(0.0, 1.0, 0.0),
                Vector3::new(0.3, 0.4, 0.5),
            ][random.below(3) as usize];
            let from = if pts.is_empty() {
                Point3::new(0.5, -0.25, 3.0)
            } else {
                pts[random.below(pts.len() as u64) as usize]
            };
            pts.push(from + axis * step);
        }
        let low: Vec<Option<f64>> = (0..count)
            .map(|_| match random.below(4) {
                0 => None,
                1 => Some(s),
                2 => Some(s * (0.001 + 0.999 * random.unit())),
                _ => Some(5e-324),
            })
            .collect();
        let bare = scatter(&pts, &vec![None; count]);
        let with = scatter(&pts, &low);
        let expected = old_first_bad(&pts, t);
        faults += usize::from(expected.is_some());
        passes += usize::from(expected.is_none());
        assert_eq!(
            named(&bare, bare.validate_structure(t)),
            expected,
            "case {case_number}"
        );
        assert_eq!(
            named(&with, with.validate_structure(t)),
            expected,
            "case {case_number} {low:?}"
        );
    }
    assert!(faults > 5 && passes > 5, "{faults} faults {passes} passes");
}

// (c) Translating every position by an exact offset, and scaling every
// position and tolerance (the session's too) by a power of two, leave the
// result and the vertex named as they were. Sessions from 2^-30 to 2^10,
// offsets up to about 1e11 times the tolerance.
#[test]
fn translation_and_power_of_two_scaling_change_nothing() {
    let mut random = Random(0x0bad_cafe_f00d_0001);
    for case_number in 0..cases() / 2 {
        let case = random_case(&mut random, true);
        let expected = oracle(&case);
        let first = -30 + random.range(0, 40) as i32;
        let second = -30 + random.range(0, 40) as i32;
        // 1e11 times s is 1.6e12 u.
        let big = |random: &mut Random| random.range(-1_600_000_000_000, 1_600_000_000_000);
        let offsets = [
            [0, 0, 0],
            [big(&mut random), big(&mut random), big(&mut random)],
            [big(&mut random), 0, -big(&mut random)],
        ];
        for exponent in [first, second] {
            for offset in offsets {
                let (body, t) = build(&case, exponent, offset);
                assert_eq!(
                    named(&body, body.validate_structure(t)),
                    expected,
                    "case {case_number} 2^{exponent} {offset:?} {case:?}"
                );
            }
        }
    }
}

#[test]
fn the_extremes_of_sessions_and_offsets_agree_with_the_oracle() {
    let mut random = Random(0x0bad_cafe_f00d_0002);
    for case_number in 0..cases() / 10 {
        let case = random_case(&mut random, true);
        for exponent in [-30, -29, 0, 9, 10] {
            for offset in [
                [1_600_000_000_000, 0, 0],
                [0, -1_600_000_000_000, 1_600_000_000_000],
                [1, 2, 3],
            ] {
                check_against_oracle(&case, exponent, offset, &format!("case {case_number}"));
            }
        }
    }
}

// (d) Permuting storage order keeps the set of bad middles the same. The
// vertex named is always a member of it with the largest effective tolerance
// there; only the choice among equal ones follows the storage order.
#[test]
fn permuting_storage_keeps_the_bad_set_and_the_largest_tolerance() {
    let mut random = Random(0x5555_aaaa_1357_9bdf);
    let (mut seen_tie_break, mut checked) = (0, 0);
    for case_number in 0..cases() / 4 {
        let case = random_case(&mut random, true);
        let bad: Vec<usize> = bad_middles(&case);
        let top = bad.iter().map(|&j| case[j].stored.r()).max();
        for _ in 0..3 {
            // A Fisher-Yates shuffle: `order[new] = old`.
            let mut order: Vec<usize> = (0..case.len()).collect();
            for i in (1..order.len()).rev() {
                order.swap(i, random.below(i as u64 + 1) as usize);
            }
            let permuted: Vec<Spec> = order.iter().map(|&old| case[old]).collect();
            let mut bad_after: Vec<usize> = bad_middles(&permuted)
                .into_iter()
                .map(|new| order[new])
                .collect();
            bad_after.sort_unstable();
            assert_eq!(bad_after, bad, "case {case_number}");
            let (body, t) = build(&permuted, 0, [0, 0, 0]);
            let got = named(&body, body.validate_structure(t));
            match (got, top) {
                (None, None) => {}
                (Some(new), Some(top)) => {
                    assert!(bad.contains(&order[new]), "case {case_number}");
                    assert_eq!(permuted[new].stored.r(), top, "case {case_number}");
                    assert_eq!(got, oracle(&permuted), "case {case_number}");
                    let tied = bad.iter().filter(|&&j| case[j].stored.r() == top).count();
                    seen_tie_break += usize::from(tied > 1);
                    checked += 1;
                }
                _ => panic!("case {case_number}: {got:?} with bad set {bad:?}"),
            }
        }
    }
    assert!(
        checked > 100 && seen_tie_break > 0,
        "{checked} {seen_tie_break}"
    );
}

// ---------------------------------------------------------- design examples

const S: i32 = -17;

fn run(case: &[Spec]) -> Option<usize> {
    let (body, t) = build(case, S, [0, 0, 0]);
    let result = named(&body, body.validate_structure(t));
    assert_eq!(named(&body, body.validate(t)), result);
    assert_eq!(result, oracle(case));
    result
}

// (e) A loose vertex that reaches two tight, distinct vertices is a fault
// naming it, whether it is stored first, in the middle or last.
#[test]
fn a_loose_vertex_reaching_two_tight_apart_ones_is_named_wherever_it_is_stored() {
    let loose = spec(0, 0, 0, Stored::Units(32));
    let left = spec(-20, 0, 0, Stored::None);
    let right = spec(20, 0, 0, Stored::None);
    for (case, at) in [
        ([loose, left, right], 0),
        ([left, loose, right], 1),
        ([left, right, loose], 2),
        ([right, left, loose], 2),
    ] {
        assert_eq!(run(&case), Some(at), "{case:?}");
    }
    // The two tight ones are not in a fault of their own: without the loose
    // vertex the body is valid.
    assert_eq!(run(&[left, right]), None);
    // And tight, the one in the middle is valid too: 20 is not under 16.
    assert_eq!(run(&[left, spec(0, 0, 0, Stored::None), right]), None);
}

// (e) Two loose vertices can be fine where two tight ones are not.
#[test]
fn loose_ends_are_valid_where_tight_ends_are_a_fault_at_the_middle() {
    let tight = |x| spec(x, 0, 0, Stored::None);
    assert_eq!(run(&[tight(0), tight(8), tight(16)]), Some(1));
    assert_eq!(run(&[tight(8), tight(0), tight(16)]), Some(0));
    let wide = |x| spec(x, 0, 0, Stored::Units(32));
    assert_eq!(run(&[wide(0), tight(8), wide(16)]), None);
    assert_eq!(run(&[tight(8), wide(0), wide(16)]), None);
    // One loose end is enough: the pair is compared at the larger value.
    assert_eq!(
        run(&[spec(0, 0, 0, Stored::Units(17)), tight(8), tight(16)]),
        None
    );
    assert_eq!(
        run(&[tight(0), tight(8), spec(16, 0, 0, Stored::Units(17))]),
        None
    );
    // But a stored value at or below the session's does nothing.
    for stored in [Stored::Session, Stored::BelowSession] {
        assert_eq!(run(&[spec(0, 0, 0, stored), tight(8), tight(16)]), Some(1));
    }
}

// (e) Loosening one vertex with `set_vertex_tolerance` turns a valid body
// invalid, and clearing it restores it.
#[test]
fn loosening_a_vertex_invalidates_a_body_and_clearing_it_restores_it() {
    let s = 2f64.powi(S);
    let u = s / 16.0;
    let pts = [
        Point3::new(-20.0 * u, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(20.0 * u, 0.0, 0.0),
    ];
    let t = session(s);
    let mut body = scatter(&pts, &[None, None, None]);
    let vs = handles(&body);
    assert_eq!(body.validate(t), Ok(()));
    // 20 u is exactly the gap to each neighbour: apart.
    body.set_vertex_tolerance(vs[1], Some(20.0 * u)).unwrap();
    assert_eq!(body.validate(t), Ok(()));
    body.set_vertex_tolerance(vs[1], Some(21.0 * u)).unwrap();
    assert_eq!(body.validate(t), fault_at(vs[1]));
    assert_eq!(body.validate_structure(t), fault_at(vs[1]));
    body.set_vertex_tolerance(vs[1], None).unwrap();
    assert_eq!(body.validate(t), Ok(()));
    // The same through an end: it reaches the middle only, so it is valid
    // until it also reaches the other end (40 u).
    body.set_vertex_tolerance(vs[0], Some(39.0 * u)).unwrap();
    assert_eq!(body.validate(t), Ok(()));
    body.set_vertex_tolerance(vs[0], Some(41.0 * u)).unwrap();
    assert_eq!(body.validate(t), fault_at(vs[0]));
    body.set_vertex_tolerance(vs[0], None).unwrap();
    assert_eq!(body.validate(t), Ok(()));
}

// Two vertices at one point with different tolerances are distinct entries
// that are coincident with each other (distance 0).
#[test]
fn vertices_at_one_point_with_different_values_are_each_coincident_with_the_other() {
    let t = Stored::None;
    let l = Stored::Units(32);
    let here = |stored| spec(0, 0, 0, stored);
    // A third vertex 24 away: inside the loose one's 32, outside the tight
    // one's 16. The loose one has two neighbours that are not coincident.
    let far = spec(24, 0, 0, t);
    for case in [
        [here(l), here(t), far],
        [here(t), here(l), far],
        [far, here(t), here(l)],
    ] {
        let at = case.iter().position(|p| p.stored == l).unwrap();
        assert_eq!(run(&case), Some(at), "{case:?}");
    }
    // Both loose, equal: merged into one entry, which is coincident with
    // the third at 32 and there is no fault.
    assert_eq!(run(&[here(l), here(l), far]), None);
    // Two tight copies at one point and one vertex 8 away: all coincident.
    assert_eq!(run(&[here(t), here(t), spec(8, 0, 0, t)]), None);
}

// Of the faults in one body, the one with the larger tolerance is named,
// even when a tighter one is stored first.
#[test]
fn the_loosest_bad_middle_is_named_before_an_earlier_tighter_one() {
    let t = Stored::None;
    let tight_fault = [spec(0, 0, 0, t), spec(8, 0, 0, t), spec(16, 0, 0, t)];
    // 1000 away, in y: a second fault, around a vertex of 20: it reaches two
    // vertices 30 apart on each side along x.
    let loose_fault = [
        spec(-30, 1000, 0, t),
        spec(0, 1000, 0, Stored::Units(35)),
        spec(30, 1000, 0, t),
    ];
    let mut case = tight_fault.to_vec();
    case.extend(loose_fault);
    assert_eq!(bad_middles(&case), vec![1, 4]);
    assert_eq!(run(&case), Some(4));
    // And the other way round in storage: still the loose one.
    let mut case = loose_fault.to_vec();
    case.extend(tight_fault);
    assert_eq!(run(&case), Some(1));
}

// Equal tolerances: the first in storage order.
#[test]
fn among_equal_tolerances_the_first_in_storage_order_is_named() {
    let t = Stored::None;
    let l = Stored::Units(35);
    let one = [spec(-30, 0, 0, t), spec(0, 0, 0, l), spec(30, 0, 0, t)];
    let two = [
        spec(-30, 1000, 0, t),
        spec(0, 1000, 0, l),
        spec(30, 1000, 0, t),
    ];
    let case: Vec<Spec> = one.iter().chain(&two).copied().collect();
    assert_eq!(run(&case), Some(1));
    let case: Vec<Spec> = two.iter().chain(&one).copied().collect();
    assert_eq!(run(&case), Some(1));
}

// (b) A pair's coincidence does not depend on which vertex is stored first
// or which is the loose one. A probe halfway between the two sees the pair:
// it is coincident with both (it is 8 or 15 from each, under 16), so it is a
// fault exactly when the two are apart, that is when the gap `g` is not
// under the larger of their tolerances.
#[test]
fn a_pairs_coincidence_does_not_depend_on_storage_order_or_on_which_is_loose() {
    let mut checked = 0;
    for gap in [16, 18, 24, 30] {
        for ra in [16, 17, 18, 24, 29, 30, 31, 32, 40] {
            for rb in [16, 17, 18, 24, 29, 30, 31, 32, 40] {
                let stored = |r| {
                    if r == 16 {
                        Stored::None
                    } else {
                        Stored::Units(r)
                    }
                };
                let a = spec(0, 0, 0, stored(ra));
                let b = spec(gap, 0, 0, stored(rb));
                let probe = spec(gap / 2, 0, 0, Stored::None);
                // Apart exactly when gap >= max(ra, rb).
                let expect_fault = gap >= ra.max(rb);
                let orders: [[Spec; 3]; 6] = [
                    [a, b, probe],
                    [b, a, probe],
                    [a, probe, b],
                    [b, probe, a],
                    [probe, a, b],
                    [probe, b, a],
                ];
                for case in orders {
                    // The probe is the only one halfway along.
                    let at = case.iter().position(|p| p.at[0] == gap / 2);
                    let got = run(&case);
                    if expect_fault {
                        assert_eq!(got, at, "gap {gap} ra {ra} rb {rb} {case:?}");
                    } else {
                        assert_eq!(got, None, "gap {gap} ra {ra} rb {rb} {case:?}");
                    }
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(checked, 4 * 9 * 9 * 6);
}

// (f) An edge's stored value never changes vertex coincidence.
#[test]
fn an_edges_stored_value_does_not_change_vertex_coincidence() {
    // A block 1.5e-5 on a side, built under a finer session, so that its
    // vertices are 1.5e-5 apart along an edge and about 2.1e-5 across a
    // face. Under 2e-5 each vertex is coincident with its three edge
    // neighbours, which are not coincident with each other: a fault. Under
    // 1e-5 nothing is coincident.
    let build_t = session(1e-6);
    let base = || {
        block([1.5e-5, 1.5e-5, 1.5e-5], &world(), build_t)
            .unwrap()
            .body
    };
    for check_t in [
        session(2e-5),
        session(1e-5),
        session(1.5e-5),
        session(1.6e-5),
    ] {
        let bare = base();
        let expected = bare.validate_structure(check_t);
        let mut loose = base();
        let edges: Vec<_> = loose.edges().iter().map(|(h, _)| h).collect();
        for &e in &edges {
            loose
                .set_edge_tolerance(e, Some(check_t.max_entity_linear()))
                .unwrap();
        }
        assert_eq!(loose.validate_structure(check_t), expected, "{check_t:?}");
        // One at a time, too.
        for &e in &edges {
            let mut one = base();
            one.set_edge_tolerance(e, Some(check_t.max_entity_linear()))
                .unwrap();
            assert_eq!(one.validate_structure(check_t), expected, "{check_t:?}");
        }
    }
    // The first of them is a fault, so the comparison above has teeth, and
    // a value on a vertex does change it.
    let t = session(2e-5);
    let bare = base();
    assert!(bare.validate_structure(t).is_err());
    let t = session(1e-5);
    assert_eq!(bare.validate_structure(t), Ok(()));
    let mut with_vertex = base();
    let first = handles(&with_vertex)[0];
    with_vertex
        .set_vertex_tolerance(first, Some(t.max_entity_linear()))
        .unwrap();
    // It reaches all seven others, and some of them are 1.5e-5 apart.
    assert_eq!(with_vertex.validate_structure(t), fault_at(first));
}

// ------------------------------------------------------------------- speed

fn time_to_validate(case: &[Spec], exponent: i32) -> Duration {
    let (body, t) = build(case, exponent, [0, 0, 0]);
    let start = Instant::now();
    assert_eq!(body.validate_structure(t), Ok(()));
    start.elapsed()
}

// Many vertices at one point cost the cube of their number once; with two
// tolerances at the one point they still cost nearly nothing. The bound is
// generous, for slow and debug builds.
#[test]
fn many_vertices_at_one_point_with_two_tolerances_validate_quickly() {
    let case: Vec<Spec> = (0..4_000)
        .map(|i| {
            spec(
                0,
                0,
                0,
                if i % 2 == 0 {
                    Stored::None
                } else {
                    Stored::Units(40)
                },
            )
        })
        .collect();
    let elapsed = time_to_validate(&case, -17);
    assert!(elapsed < Duration::from_secs(5), "{elapsed:?}");
}

// A loose vertex among many tight ones, each tight one coincident with it and
// not with each other, is a fault found without trying every triple: its
// cost is that of the pairs.
#[test]
fn a_loose_vertex_among_many_tight_ones_is_found_quickly() {
    let mut case = vec![spec(0, 0, 0, Stored::Units(160))];
    // 2000 tight vertices scattered in a cube 300 u across. The loose one
    // reaches about 1200 of them, and some of those are far apart.
    let mut random = Random(77);
    while case.len() < 2000 {
        let p = [
            random.range(-150, 150),
            random.range(-150, 150),
            random.range(-150, 150),
        ];
        case.push(spec(p[0], p[1], p[2], Stored::None));
    }
    let (body, t) = build(&case, -17, [0, 0, 0]);
    let start = Instant::now();
    let result = body.validate_structure(t);
    let elapsed = start.elapsed();
    assert!(result.is_err());
    assert_eq!(named(&body, result), oracle_fast(&case));
    assert!(elapsed < Duration::from_secs(10), "{elapsed:?}");
}

/// The oracle for one loose vertex at index 0 and all others tight: the
/// loose vertex, if it reaches two vertices that are apart, else the answer
/// of a tight pair search. Only used where the loose vertex is a fault.
fn oracle_fast(case: &[Spec]) -> Option<usize> {
    let centre = &case[0];
    let near: Vec<usize> = (1..case.len())
        .filter(|&i| coincident(&case[i], centre))
        .collect();
    let apart = near.iter().any(|&i| {
        near.iter()
            .any(|&k| i != k && !coincident(&case[i], &case[k]))
    });
    if apart { Some(0) } else { oracle(case) }
}
