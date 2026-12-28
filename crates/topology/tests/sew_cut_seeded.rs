//! Seeded random sequences of `Body::sew_edges` and `Body::cut_edge`, P5-7
//! part 3. An oracle test added after both operators, not written before them.
//!
//! Each sequence starts from a unit block with some faces removed. Every call
//! is chosen by `test_bodies::placements::Rng` among calls that must succeed:
//! a cut of any edge with a face on both sides, or a sew of any two free
//! halfedges, with survivors drawn from the ends that meet. Candidates are
//! taken in arena order, so a seed always gives the same sequence.
//!
//! After every call the body must pass `validate_structure`, and each shell
//! must be one connected piece whose counts, all walked, give a whole genus
//! of at least 0 in `V - E + F + B - (L - F) = 2 - 2G`. Every vertex must start
//! at most one free halfedge and have one fan, walked by `next(twin(h))`. A
//! sew's change in (V, E, B, S, G) must be the one worked out from the
//! halfedges before it. A cut's change in V and E is worked out the same way,
//! and its change in B, S and G must undo what sewing its two new free
//! halfedges back together would do. Since no eligible sew is refused and no pinched or
//! non-manifold vertex ever appears, these sequences are the evidence that
//! a sew cannot pinch a vertex (decisions PR-307), and that the plan's refusal
//! for it has nothing to refuse.

use rcad_topology::{Body, BodyKind, Face, HalfEdge, Handle, LoopBoundary, Shell, Vertex};
use std::collections::{HashMap, HashSet};
use test_bodies::placements::Rng;
use test_bodies::{block, world};

fn tol() -> numeric::Tolerance {
    numeric::Tolerance::default()
}

fn twin(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn next(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().next()
}

fn origin(body: &Body, h: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(h).unwrap().origin()
}

fn end(body: &Body, h: Handle<HalfEdge>) -> Handle<Vertex> {
    origin(body, twin(body, h))
}

fn is_free(body: &Body, h: Handle<HalfEdge>) -> bool {
    body.halfedges().get(h).unwrap().parent_loop().is_none()
}

fn face_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body.halfedges().get(h).unwrap().parent_loop().unwrap();
    body.loops().get(bound).unwrap().face()
}

fn shell_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Shell> {
    body.faces().get(face_of(body, h)).unwrap().shell()
}

fn cycle(body: &Body, first: Handle<HalfEdge>) -> Vec<Handle<HalfEdge>> {
    let mut all = vec![first];
    loop {
        let after = next(body, all[all.len() - 1]);
        if after == first {
            return all;
        }
        assert!(all.len() <= body.halfedges().len(), "cycle does not close");
        all.push(after);
    }
}

fn halfedges_of(body: &Body, face: Handle<Face>) -> Vec<Handle<HalfEdge>> {
    let face = body.faces().get(face).unwrap();
    let loops = std::iter::once(face.outer_loop()).chain(face.inner_loops().iter().copied());
    loops
        .flat_map(|bound| match body.loops().get(bound).unwrap().boundary() {
            LoopBoundary::HalfEdges(first) => cycle(body, first),
            LoopBoundary::Vertex(_) => panic!("a loop with no edges"),
        })
        .collect()
}

// ---------------------------------------------------------------- oracle

/// (V, E, F, L, S, B, G) of the whole body.
type Counts = [i64; 7];

fn n(len: usize) -> i64 {
    i64::try_from(len).unwrap()
}

/// Checks the structure, the fans and each shell, and returns the body's
/// counts, summed over its shells.
fn counts(body: &Body, at: &str) -> Counts {
    assert_eq!(body.validate_structure(tol()), Ok(()), "{at}");
    one_fan_each(body, at);
    let mut total = [0; 7];
    for (shell, data) in body.shells().iter() {
        let [v, e, f, l, b, g] = shell_counts(body, shell, data.faces(), at);
        for (sum, count) in total.iter_mut().zip([v, e, f, l, 1, b, g]) {
            *sum += count;
        }
    }
    let stored = [
        n(body.vertices().len()),
        n(body.edges().len()),
        n(body.faces().len()),
        n(body.loops().len()),
        n(body.shells().len()),
    ];
    assert_eq!(total[..5], stored, "each entity in one shell: {at}");
    total
}

/// (V, E, F, L, B, G) of one shell, walked from its faces, after checking
/// that its faces are connected and name it.
fn shell_counts(body: &Body, shell: Handle<Shell>, faces: &[Handle<Face>], at: &str) -> [i64; 6] {
    let mut halfedges = HashSet::new();
    let mut loops = 0;
    for &face in faces {
        let data = body.faces().get(face).unwrap();
        assert_eq!(data.shell(), shell, "{at}");
        loops += 1 + data.inner_loops().len();
        for h in halfedges_of(body, face) {
            halfedges.insert(h);
            halfedges.insert(twin(body, h));
        }
    }
    let mut reached = HashSet::from([faces[0]]);
    let mut todo = vec![faces[0]];
    while let Some(face) = todo.pop() {
        for h in halfedges_of(body, face) {
            let across = twin(body, h);
            if !is_free(body, across) && reached.insert(face_of(body, across)) {
                todo.push(face_of(body, across));
            }
        }
    }
    assert_eq!(reached.len(), faces.len(), "a shell in one piece: {at}");
    let vertices: HashSet<_> = halfedges.iter().map(|&h| origin(body, h)).collect();
    let mut boundaries = 0;
    let mut seen = HashSet::new();
    for &h in &halfedges {
        if is_free(body, h) && !seen.contains(&h) {
            let round = cycle(body, h);
            assert!(round.iter().all(|r| halfedges.contains(r)), "{at}");
            seen.extend(round);
            boundaries += 1;
        }
    }
    let [v, e, f, l, b] = [
        n(vertices.len()),
        n(halfedges.len() / 2),
        n(faces.len()),
        n(loops),
        boundaries,
    ];
    let twice = 2 - (v - e + f + b - (l - f));
    assert!(twice >= 0 && twice % 2 == 0, "2G is {twice}: {at}");
    [v, e, f, l, b, twice / 2]
}

/// Each vertex starts at most one free halfedge (no `PinchedBoundary`), and
/// `next(twin(h))` from any halfedge it starts reaches all of them (one fan,
/// no `NonManifoldVertex`).
fn one_fan_each(body: &Body, at: &str) {
    let mut out: HashMap<Handle<Vertex>, Vec<Handle<HalfEdge>>> = HashMap::new();
    for (h, halfedge) in body.halfedges().iter() {
        out.entry(halfedge.origin()).or_default().push(h);
    }
    for (vertex, _) in body.vertices().iter() {
        let starts = &out[&vertex];
        let free = starts.iter().filter(|&&h| is_free(body, h)).count();
        assert!(free <= 1, "pinched vertex: {at}");
        let mut h = starts[0];
        let mut round = 0;
        loop {
            h = next(body, twin(body, h));
            round += 1;
            if h == starts[0] || round > starts.len() {
                break;
            }
        }
        assert_eq!(round, starts.len(), "non-manifold vertex: {at}");
    }
}

/// The change in (B, S, G) that sewing `keep` to `gone` makes: two cycles
/// become one, or none if both were single closed halfedges; one cycle
/// splits in two unless the two are next to each other, and a cycle of two
/// is used up. Two shells become one; two cycles of one shell add a handle.
fn sewn_change(body: &Body, keep: Handle<HalfEdge>, gone: Handle<HalfEdge>) -> [i64; 3] {
    let round = cycle(body, keep);
    let two_shells = shell_of(body, twin(body, keep)) != shell_of(body, twin(body, gone));
    if !round.contains(&gone) {
        let both_closed = round.len() == 1 && cycle(body, gone).len() == 1;
        let db = if both_closed { -2 } else { -1 };
        return if two_shells { [db, -1, 0] } else { [db, 0, 1] };
    }
    let adjacent = next(body, keep) == gone || next(body, gone) == keep;
    match (adjacent, round.len()) {
        (true, 2) => [-1, 0, 0],
        (true, _) => [0, 0, 0],
        (false, _) => [1, 0, 0],
    }
}

fn change(before: Counts, after: Counts) -> [i64; 5] {
    let d = |i: usize| after[i] - before[i];
    assert_eq!([d(2), d(3)], [0, 0], "F and L stay");
    [d(0), d(1), d(5), d(4), d(6)]
}

// ---------------------------------------------------------------- driver

/// What the sequences did, to show they covered every kind of call.
#[derive(Default, Debug)]
struct Seen {
    shells_joined: usize,
    handles_made: usize,
    cycles_split: usize,
    fans_closed: usize,
    closed_sewn: usize,
    shells_split: usize,
    handles_cut: usize,
    closed_cut: usize,
    ends_split: usize,
}

fn pick<T: Copy>(rng: &mut Rng, from: &[T]) -> T {
    let count = u64::try_from(from.len()).unwrap();
    from[usize::try_from(rng.below(count)).unwrap()]
}

fn sew(body: &mut Body, rng: &mut Rng, free: &[Handle<HalfEdge>], seen: &mut Seen, at: &str) {
    let keep = pick(rng, free);
    let others: Vec<_> = free.iter().copied().filter(|&h| h != keep).collect();
    let gone = pick(rng, &others);
    let (p, q, p2, q2) = (
        origin(body, keep),
        end(body, keep),
        end(body, gone),
        origin(body, gone),
    );
    let closed = p == q || p2 == q2;
    let survivors = if closed {
        let one = pick(rng, &[p, q, p2, q2]);
        [one, one]
    } else {
        [pick(rng, &[p, p2]), pick(rng, &[q, q2])]
    };
    let ends: HashSet<_> = [p, q, p2, q2].into();
    let kept: HashSet<_> = survivors.into();
    let [db, ds, dg] = sewn_change(body, keep, gone);
    let fan = next(body, keep) == gone || next(body, gone) == keep;
    let before = counts(body, at);
    let sewn = body.sew_edges(keep, gone, survivors, None);
    assert!(sewn.is_ok(), "{sewn:?}: {at}");
    let dv = n(kept.len()) - n(ends.len());
    let made = change(before, counts(body, at));
    assert_eq!(made, [dv, -1, db, ds, dg], "(V, E, B, S, G): {at}");
    seen.shells_joined += usize::from(ds == -1);
    seen.handles_made += usize::from(dg == 1);
    seen.cycles_split += usize::from(db == 1);
    seen.fans_closed += usize::from(fan);
    seen.closed_sewn += usize::from(closed);
}

fn cut(body: &mut Body, rng: &mut Rng, inner: &[Handle<HalfEdge>], seen: &mut Seen, at: &str) {
    let keep = pick(rng, inner);
    let (p, q) = (origin(body, keep), end(body, keep));
    let free_from: HashSet<_> = body
        .halfedges()
        .iter()
        .filter(|&(h, _)| is_free(body, h))
        .map(|(_, halfedge)| halfedge.origin())
        .collect();
    let on_boundary = |v| i64::from(free_from.contains(&v));
    let dv = if p == q {
        1 + on_boundary(p)
    } else {
        on_boundary(p) + on_boundary(q)
    };
    let before = counts(body, at);
    let cut = body.cut_edge(keep);
    let g = cut.unwrap_or_else(|e| panic!("{e:?}: {at}"));
    let made = change(before, counts(body, at));
    let [db, ds, dg] = sewn_change(body, twin(body, keep), g);
    assert_eq!(made, [dv, 1, -db, -ds, -dg], "(V, E, B, S, G): {at}");
    seen.shells_split += usize::from(ds == -1);
    seen.handles_cut += usize::from(dg == 1);
    seen.closed_cut += usize::from(p == q);
    seen.ends_split += usize::from(dv > 0);
}

/// Up to `steps` calls from `body`, stopping early if no call is possible.
fn run(mut body: Body, seed: u64, steps: usize, seen: &mut Seen, name: &str) {
    let mut rng = Rng::new(seed);
    counts(&body, &format!("{name}, seed {seed}, start"));
    for step in 0..steps {
        let all: Vec<_> = body.halfedges().iter().map(|(h, _)| h).collect();
        let free: Vec<_> = all.iter().copied().filter(|&h| is_free(&body, h)).collect();
        let inner: Vec<_> = all
            .iter()
            .copied()
            .filter(|&h| !is_free(&body, h) && !is_free(&body, twin(&body, h)))
            .collect();
        let (can_sew, can_cut) = (free.len() >= 2, !inner.is_empty());
        if !can_sew && !can_cut {
            return;
        }
        let sewing = can_sew && (!can_cut || rng.below(2) == 0);
        let call = if sewing { "sew" } else { "cut" };
        let at = format!("{name}, seed {seed}, step {step}, {call}");
        if sewing {
            sew(&mut body, &mut rng, &free, seen, &at);
        } else {
            cut(&mut body, &mut rng, &inner, seen, &at);
        }
    }
}

// ---------------------------------------------------------------- shapes

/// The six faces of the unit block, each as the axis and value its corners
/// share.
const SIDES: [(usize, f64); 6] = [(0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0), (2, 0.0), (2, 1.0)];

/// A unit block with the faces in `removed` taken away.
fn block_without(removed: &[(usize, f64)]) -> Body {
    let mut body = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let faces: Vec<_> = body
        .faces()
        .iter()
        .map(|(f, _)| f)
        .filter(|&f| {
            let corners = halfedges_of(&body, f).into_iter().map(|h| {
                let p = body.vertices().get(origin(&body, h)).unwrap().position();
                [p.x, p.y, p.z]
            });
            let corners: Vec<_> = corners.collect();
            removed
                .iter()
                .any(|&(axis, value)| corners.iter().all(|c| c[axis] == value))
        })
        .collect();
    assert_eq!(faces.len(), removed.len());
    body.remove_faces(&faces).unwrap();
    body.set_kind(BodyKind::Sheet);
    body
}

#[test]
fn seeded_sews_and_cuts_keep_every_shell_sound_and_never_pinch() {
    let shapes: [(&str, &[(usize, f64)]); 4] = [
        ("a closed block", &[]),
        ("an open box", &SIDES[5..]),
        ("a tube", &[SIDES[4], SIDES[5]]),
        ("two squares", &SIDES[..4]),
    ];
    let mut seen = Seen::default();
    for seed in 0..40 {
        for (name, removed) in shapes {
            run(block_without(removed), seed, 30, &mut seen, name);
        }
        let mut rng = Rng::new(1000 + seed);
        let mut removed: Vec<_> = SIDES.into_iter().filter(|_| rng.below(2) == 0).collect();
        removed.truncate(5);
        let name = format!("a block without {removed:?}");
        run(block_without(&removed), seed, 30, &mut seen, &name);
    }
    let counted = [
        seen.shells_joined,
        seen.handles_made,
        seen.cycles_split,
        seen.fans_closed,
        seen.closed_sewn,
        seen.shells_split,
        seen.handles_cut,
        seen.closed_cut,
        seen.ends_split,
    ];
    assert!(counted.iter().all(|&count| count > 0), "{seen:?}");
}
