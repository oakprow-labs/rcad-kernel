use super::*;
use std::collections::BTreeMap;

/// A side of a face: the edge, as the place of its middle, and the vertex that it
/// starts at.
type Turn = [usize; 2];

/// A face as its loops, the outer one first, each from its least side on, and
/// whether it has the sense of its surface.
type Outline = (bool, Vec<Vec<Turn>>);

/// A body without its IDs and handles: the faces of each shell.
type Shape = Vec<Vec<Outline>>;

/// Places that vertices and middles of edges are at.
#[derive(Default)]
pub(super) struct Sites(Vec<Point3>);

impl Sites {
    pub(super) fn of(&mut self, at: Point3) -> usize {
        let near = |site: &Point3| (*site - at).length() < 4.0 * T;
        if let Some(found) = self.0.iter().position(near) {
            return found;
        }
        self.0.push(at);
        self.0.len() - 1
    }

    fn shape(&mut self, body: &Body) -> Shape {
        let mut shells = Vec::new();
        for (_, shell) in body.shells().iter() {
            let mut faces: Vec<_> = shell
                .faces()
                .iter()
                .map(|&face| self.outline(body, face))
                .collect();
            faces.sort();
            shells.push(faces);
        }
        shells.sort();
        shells
    }

    fn outline(&mut self, body: &Body, face: Handle<Face>) -> Outline {
        let face = body.faces().get(face).unwrap();
        let mut turn = |halfedge: Handle<HalfEdge>| {
            let halfedge = body.halfedges().get(halfedge).unwrap();
            let start = body.vertices().get(halfedge.origin()).unwrap();
            let curve = body.edges().get(halfedge.edge()).unwrap().curve();
            let domain = curve.domain();
            let middle = curve
                .evaluate(0.5 * (domain.start() + domain.end()))
                .unwrap();
            [self.of(middle), self.of(start.position())]
        };
        let mut bounds = |bound| -> Vec<Turn> {
            let turns: Vec<_> = around(body, bound).into_iter().map(&mut turn).collect();
            from_least(turns)
        };
        let outer = bounds(face.outer_loop());
        let mut inner: Vec<_> = face.inner_loops().iter().map(|&l| bounds(l)).collect();
        inner.sort();
        (face.same_sense(), [vec![outer], inner].concat())
    }
}

fn from_least(mut turns: Vec<Turn>) -> Vec<Turn> {
    let least = (0..turns.len()).min_by_key(|&i| turns[i]).unwrap();
    turns.rotate_left(least);
    turns
}

/// The same face seen from its other side.
fn turned_over((sense, loops): &Outline) -> Outline {
    let turned = |turns: &Vec<Turn>| {
        let n = turns.len();
        // A side starts where the next one did.
        let turns = (0..n).map(|i| [turns[i][0], turns[(i + 1) % n][1]]);
        from_least(turns.rev().collect())
    };
    let mut loops: Vec<_> = loops.iter().map(turned).collect();
    loops[1..].sort();
    (!sense, loops)
}

/// Pairs that have holes, seams, several lumps, a cavity and four arcs at once.
pub(super) fn pairs() -> Vec<[Solid; 2]> {
    let to = near(1.0).swap_remove(1);
    let cube = || boxed(&to, [0.0; 3], [8.0; 3]);
    let lean = frame(&to, [0.0, 0.0, 3.0], [0.28, 0.0, 0.96], [0.96, 0.0, -0.28]);
    vec![
        boxes::corner(&to, 1.0).solids,
        drums::through(&to, 1.0, 1.0).solids,
        [cube(), boxed(&to, [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0])],
        [cube(), boxed(&to, [3.0; 3], [5.0; 3])],
        [cube(), boxed(&to, [9.0; 3], [11.0; 3])],
        [cube(), drum(&to, [8.0, 4.0, -2.0], [2.0, 12.0], 1.0)],
        [
            drum(&to, [0.0; 3], [2.0, 8.0], 4.0),
            boxed(&lean, [-9.0, -9.0, 0.0], [9.0, 9.0, 12.0]),
        ],
        [
            drum(&to, [0.0; 3], [2.0, 8.0], 0.0),
            drum(&to, [2.0, 0.0, 3.0], [1.5, 8.0], 3.0),
        ],
    ]
}

/// The three results for two solids.
fn made(solids: [&Solid; 2], built: usize, seed: Option<u64>) -> [Assembled; 3] {
    let bodies = on_one_source(solids.map(|s| &s.body), built);
    let case = Case::build(bodies, seed).unwrap();
    OPERATIONS.map(|operation| case.make(operation).unwrap())
}

#[test]
fn the_order_that_operands_are_built_in_and_that_of_the_arcs_do_not_show() {
    for [a, b] in &pairs() {
        let mut sites = Sites::default();
        let want = made([a, b], 0, None).map(|made| sites.shape(&made.body));
        for (built, seed) in [(1, None), (0, Some(1)), (1, Some(2)), (0, Some(3))] {
            let found = made([a, b], built, seed).map(|made| sites.shape(&made.body));
            assert_eq!(found, want);
        }
    }
}

#[test]
fn a_box_built_from_another_corner_gives_the_same_body() {
    let (to, around) = (world(), frame(&world(), [8.0; 3], [0.0, 0.0, -1.0], RIGHT));
    // The same box, built down from its top.
    let down = boxed(&around, [-8.0, 0.0, 0.0], [0.0, 8.0, 8.0]);
    let up = boxed(&to, [0.0; 3], [8.0; 3]);
    let bar = drum(&to, [4.0, 4.0, -2.0], [2.0, 12.0], 1.0);
    let over = boxed(&to, [5.0, 4.0, 6.0], [13.0; 3]);
    for other in [&bar, &over] {
        for flip in [false, true] {
            let mut sites = Sites::default();
            let mut of = |cube| {
                let pair = if flip { [other, cube] } else { [cube, other] };
                made(pair, 0, None).map(|made| sites.shape(&made.body))
            };
            assert_eq!(of(&up), of(&down));
        }
    }
}

fn faces(shape: &Shape) -> impl Iterator<Item = &Outline> {
    shape.iter().flatten()
}

// What is outside the other operand bounds the union, and what is inside bounds
// the intersection. A subtraction has the one of the first operand as it is, and
// the other of the second turned over.
#[test]
fn operands_in_either_order_give_the_same_faces() {
    for [a, b] in &pairs() {
        let mut sites = Sites::default();
        let [union, common, less] = made([a, b], 0, None).map(|made| sites.shape(&made.body));
        let back = made([b, a], 0, None).map(|made| sites.shape(&made.body));
        assert_eq!([&back[0], &back[1]], [&union, &common]);

        let mut count: BTreeMap<Outline, usize> = BTreeMap::new();
        for face in faces(&union).chain(faces(&common)) {
            *count.entry(face.clone()).or_default() += 1;
        }
        assert!(count.values().all(|&n| n == 1));
        for face in faces(&less).chain(faces(&back[2])) {
            let as_it_is = faces(&union).any(|f| f == face);
            let key = if as_it_is {
                face.clone()
            } else {
                turned_over(face)
            };
            assert!(as_it_is || faces(&common).any(|f| *f == key));
            assert_eq!(count.remove(&key), Some(1));
        }
        assert!(count.is_empty());
    }
}

/// Random boxes and drums that pass through each other. Returns how many pairs
/// were made and how many a step before refused.
fn sweep(seeds: std::ops::Range<u64>) -> [usize; 2] {
    let mut seen = [0; 2];
    for seed in seeds {
        let mut random = Placements::new(seed, 50.0, tolerance()).unwrap();
        let mut rng = Rng::new(seed);
        let mut solid = |round: bool| {
            let to = turned(&mut random, 3.0);
            let mut size = || 2.0 + 5.0 * rng.unit();
            if round {
                let half = 0.5 * size();
                drum(&to, [0.0, 0.0, -half], [0.5 * size(), 2.0 * half], 0.0)
            } else {
                let half = [size(), size(), size()].map(|s| 0.5 * s);
                boxed(&to, half.map(|h| -h), half)
            }
        };
        let solids = [solid(false), solid(seed % 2 == 1)];
        let [a, b] = &solids;
        let bodies = on_one_source([&a.body, &b.body], 0);
        let Ok(case) = Case::build(bodies, None) else {
            seen[1] += 1;
            continue;
        };
        let volumes = OPERATIONS.map(|operation| {
            let made = case.make(operation).unwrap();
            let shapes = [&a.shape, &b.shape];
            // One of them can be inside the other.
            assert_sound(&case, &made, case.arcs.is_empty());
            let about = (world().origin(), 6.0);
            assert_membership(&made.body, operation, shapes, about, (&mut rng, 40));
            measures(&made.body, 1e4)[0]
        });
        let own = case.bodies.each_ref().map(|body| measures(body, 1e4)[0]);
        let [union, common, less] = volumes;
        // The fit of an arc on a drum may be off by the tolerance.
        assert!((union + common - own[0] - own[1]).abs() < 100.0 * T);
        assert!((less + common - own[0]).abs() < 100.0 * T);
        seen[0] += 1;
    }
    seen
}

#[test]
fn random_pairs_agree_with_the_solids() {
    let [made, refused] = sweep(0..40);
    assert!(made >= 25, "{made} made, {refused} refused");
}

// The history is told from the edge that stays.
#[test]
fn the_edge_of_an_arc_is_that_of_the_first_operand() {
    for [a, b] in pairs() {
        for solids in [[&a, &b], [&b, &a]] {
            let case = Case::new(solids);
            let split = &case.splits[0];
            for operation in OPERATIONS {
                let made = case.make(operation).unwrap();
                for (&arc, edge) in split.arcs.iter().zip(&made.arcs) {
                    let arc = split.body.halfedges().get(arc).unwrap().edge();
                    let want = split.body.edges().id(arc).unwrap();
                    assert_eq!(made.body.edges().id(edge.unwrap()).unwrap(), want);
                }
            }
        }
    }
}
