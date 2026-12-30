//! The cell oracle against cases counted by hand, and against the table of
//! docs/drafts/phase-5.md section 6 for all 2197 relations of two boxes.

use test_bodies::cells::Cells;

fn cube(at: [i32; 3]) -> Cells {
    let [x, y, z] = at;
    Cells::block(at, [x + 1, y + 1, z + 1])
}

struct Counts {
    volume: usize,
    area: usize,
    lumps: usize,
    cavities: usize,
    euler: i64,
    genus: Option<usize>,
}

fn counts(cells: &Cells) -> Counts {
    Counts {
        volume: cells.volume(),
        area: cells.area(),
        lumps: cells.lumps(),
        cavities: cells.cavities(),
        euler: cells.boundary_euler(),
        genus: cells.genus(),
    }
}

fn assert_counts(cells: &Cells, expected: Counts) {
    let found = counts(cells);
    assert_eq!(found.volume, expected.volume, "volume");
    assert_eq!(found.area, expected.area, "area");
    assert_eq!(found.lumps, expected.lumps, "lumps");
    assert_eq!(found.cavities, expected.cavities, "cavities");
    assert_eq!(found.euler, expected.euler, "boundary Euler characteristic");
    assert_eq!(found.genus, expected.genus, "genus");
    assert_eq!(cells.is_manifold(), expected.genus.is_some(), "manifold");
}

#[test]
fn one_cell_is_a_cube() {
    let expected = Counts {
        volume: 1,
        area: 6,
        lumps: 1,
        cavities: 0,
        euler: 8 - 12 + 6,
        genus: Some(0),
    };
    assert_counts(&cube([0, 0, 0]), expected);
}

#[test]
fn the_empty_set_has_nothing() {
    let expected = Counts {
        volume: 0,
        area: 0,
        lumps: 0,
        cavities: 0,
        euler: 0,
        genus: Some(0),
    };
    assert_counts(&Cells::default(), expected);
}

/// A box holds the cells from `lo` up to but not including `hi`: `lo <= i < hi`
/// on each axis.
#[test]
fn a_box_is_half_open() {
    let (lo, hi) = ([-1, 0, 2], [1, 3, 6]);
    let cells = Cells::block(lo, hi);
    assert_eq!(cells.volume(), 2 * 3 * 4);
    for axis in 0..3 {
        let probe = |at: i32| {
            let mut cell = lo;
            cell[axis] = at;
            cells.contains(cell)
        };
        assert!(!probe(lo[axis] - 1), "lo - 1 on axis {axis}");
        assert!(probe(lo[axis]), "lo on axis {axis}");
        assert!(probe(hi[axis] - 1), "hi - 1 on axis {axis}");
        assert!(!probe(hi[axis]), "hi on axis {axis}");
    }
}

/// `hi == lo` on any one axis is empty; `hi == lo + 1` is one layer; `hi < lo`
/// is empty too.
#[test]
fn a_box_with_no_extent_is_empty() {
    for axis in 0..3 {
        let with_hi = |at: i32| {
            let mut hi = [2, 2, 2];
            hi[axis] = at;
            Cells::block([0, 0, 0], hi)
        };
        assert!(with_hi(0).is_empty(), "hi == lo on axis {axis}");
        assert_eq!(with_hi(1).volume(), 4, "hi == lo + 1 on axis {axis}");
        assert!(with_hi(-1).is_empty(), "hi < lo on axis {axis}");
    }
}

#[test]
fn cubes_touching_at_a_face_are_one_lump() {
    let expected = Counts {
        volume: 2,
        area: 10,
        lumps: 1,
        cavities: 0,
        euler: 12 - 20 + 10,
        genus: Some(0),
    };
    assert_counts(&cube([0, 0, 0]).union(&cube([1, 0, 0])), expected);
}

/// Two cubes on one edge: 14 vertices, 23 edges and 12 squares, counting the
/// shared edge once.
#[test]
fn cubes_touching_at_an_edge_are_non_manifold() {
    let expected = Counts {
        volume: 2,
        area: 12,
        lumps: 2,
        cavities: 0,
        euler: 14 - 23 + 12,
        genus: None,
    };
    assert_counts(&cube([0, 0, 0]).union(&cube([1, 1, 0])), expected);
}

#[test]
fn cubes_touching_at_a_vertex_are_non_manifold() {
    let expected = Counts {
        volume: 2,
        area: 12,
        lumps: 2,
        cavities: 0,
        euler: 15 - 24 + 12,
        genus: None,
    };
    assert_counts(&cube([0, 0, 0]).union(&cube([1, 1, 1])), expected);
}

/// The same touches, on the empty side: two cavities that meet at a vertex.
#[test]
fn cavities_touching_at_a_vertex_are_non_manifold() {
    let cells = Cells::block([0, 0, 0], [4, 4, 4])
        .difference(&cube([1, 1, 1]))
        .difference(&cube([2, 2, 2]));
    let expected = Counts {
        volume: 62,
        area: 96 + 12,
        lumps: 1,
        cavities: 2,
        euler: (8 - 12 + 6) + (15 - 24 + 12),
        genus: None,
    };
    assert_counts(&cells, expected);
}

#[test]
fn cavities_touching_at_an_edge_are_non_manifold() {
    let cells = Cells::block([0, 0, 0], [4, 4, 3])
        .difference(&cube([1, 1, 1]))
        .difference(&cube([2, 2, 1]));
    assert_eq!(cells.cavities(), 2);
    assert!(!cells.is_manifold());
    assert_eq!(cells.genus(), None);
}

/// A 3 × 3 × 3 block less its centre: two spheres, the outside and the cavity.
#[test]
fn a_cavity_is_a_second_shell() {
    let cells = Cells::block([0, 0, 0], [3, 3, 3]).difference(&cube([1, 1, 1]));
    let expected = Counts {
        volume: 26,
        area: 54 + 6,
        lumps: 1,
        cavities: 1,
        euler: 2 + 2,
        genus: Some(0),
    };
    assert_counts(&cells, expected);
}

/// A 3 × 3 × 1 ring of eight cells round an empty one: a torus.
#[test]
fn a_ring_of_cells_has_genus_one() {
    let cells = Cells::block([0, 0, 0], [3, 3, 1]).difference(&cube([1, 1, 0]));
    let expected = Counts {
        volume: 8,
        area: 16 + 12 + 4,
        lumps: 1,
        cavities: 0,
        euler: 0,
        genus: Some(1),
    };
    assert_counts(&cells, expected);
}

/// A 3 × 3 × 3 block less a column right through it: two boxes give a handle.
#[test]
fn a_hole_through_a_block_has_genus_one() {
    let cells = Cells::block([0, 0, 0], [3, 3, 3]).difference(&Cells::block([1, 1, -1], [2, 2, 4]));
    let expected = Counts {
        volume: 24,
        area: 2 * 8 + 4 * 9 + 4 * 3,
        lumps: 1,
        cavities: 0,
        euler: 0,
        genus: Some(1),
    };
    assert_counts(&cells, expected);
}

/// Two rings side by side, apart: two lumps, genus one each.
#[test]
fn genus_adds_over_lumps() {
    let ring = |x: i32| Cells::block([x, 0, 0], [x + 3, 3, 1]).difference(&cube([x + 1, 1, 0]));
    let cells = ring(0).union(&ring(4));
    assert_eq!(cells.lumps(), 2);
    assert_eq!(cells.boundary_euler(), 0);
    assert_eq!(cells.genus(), Some(2));
}

/// A second box with its low side at the first's high side, less one, equal,
/// and plus one: overlapping, touching at a face, and apart.
#[test]
fn boxes_at_a_cell_boundary() {
    let a = Cells::block([0, 0, 0], [2, 2, 2]);
    let b = |lo: i32| Cells::block([lo, 0, 0], [lo + 2, 2, 2]);

    let overlapping = b(1);
    assert_eq!(a.union(&overlapping).lumps(), 1);
    assert_eq!(a.intersection(&overlapping).volume(), 4);

    let touching = b(2);
    assert_eq!(a.union(&touching).lumps(), 1);
    assert_eq!(a.union(&touching).area(), 2 * (8 + 8 + 4));
    assert!(a.intersection(&touching).is_empty());

    let apart = b(3);
    assert_eq!(a.union(&apart).lumps(), 2);
    assert_eq!(a.union(&apart).area(), 2 * 24);
    assert!(a.intersection(&apart).is_empty());
}

/// The 13 ways an interval can be related to [2, 5).
pub(crate) const RELATIONS: [(i32, i32); 13] = [
    (0, 1),
    (0, 2),
    (0, 3),
    (2, 3),
    (3, 4),
    (4, 5),
    (2, 5),
    (6, 7),
    (5, 6),
    (4, 6),
    (2, 6),
    (1, 6),
    (1, 5),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    OneLump,
    TwoLumps,
    Empty,
    NonManifold,
    Cavity,
}

/// Empty first, then non-manifold, then a cavity, then the lumps.
fn kind(cells: &Cells) -> Kind {
    if cells.is_empty() {
        Kind::Empty
    } else if !cells.is_manifold() {
        Kind::NonManifold
    } else if cells.cavities() > 0 {
        Kind::Cavity
    } else if cells.lumps() == 1 {
        Kind::OneLump
    } else {
        assert_eq!(cells.lumps(), 2);
        Kind::TwoLumps
    }
}

fn tally(operation: impl Fn(&Cells, &Cells) -> Cells) -> [usize; 5] {
    let a = Cells::block([2, 2, 2], [5, 5, 5]);
    let mut found = [0; 5];
    for x in RELATIONS {
        for y in RELATIONS {
            for z in RELATIONS {
                let b = Cells::block([x.0, y.0, z.0], [x.1, y.1, z.1]);
                found[kind(&operation(&a, &b)) as usize] += 1;
            }
        }
    }
    found
}

/// Columns: one lump, two lumps, empty, non-manifold, cavity.
#[test]
fn all_box_pairs_match_the_drafts_table() {
    assert_eq!(tally(Cells::union), [1215, 866, 0, 116, 0]);
    assert_eq!(tally(Cells::intersection), [729, 0, 1468, 0, 0]);
    assert_eq!(tally(Cells::difference), [2084, 48, 64, 0, 1]);
}

/// Over every result of every pair, the genus is defined exactly when the
/// boundary is manifold, and then χ(∂) is even and equals
/// 2 · (lumps + cavities − genus).
#[test]
fn genus_is_defined_exactly_when_manifold() {
    let a = Cells::block([2, 2, 2], [5, 5, 5]);
    for x in RELATIONS {
        for y in RELATIONS {
            for z in RELATIONS {
                let b = Cells::block([x.0, y.0, z.0], [x.1, y.1, z.1]);
                for result in [a.union(&b), a.intersection(&b), a.difference(&b)] {
                    let genus = result.genus();
                    assert_eq!(genus.is_some(), result.is_manifold());
                    if let Some(genus) = genus {
                        let shells = result.lumps() + result.cavities();
                        let euler = result.boundary_euler();
                        assert_eq!(euler % 2, 0);
                        assert_eq!(euler, 2 * (shells as i64 - genus as i64));
                    }
                }
            }
        }
    }
}

/// The volume identities of the draft's section 6, over every pair.
#[test]
fn volumes_obey_the_set_identities() {
    let a = Cells::block([2, 2, 2], [5, 5, 5]);
    for x in RELATIONS {
        for y in RELATIONS {
            for z in RELATIONS {
                let b = Cells::block([x.0, y.0, z.0], [x.1, y.1, z.1]);
                let (union, both) = (a.union(&b), a.intersection(&b));
                assert_eq!(union.volume() + both.volume(), a.volume() + b.volume());
                assert_eq!(a.difference(&b).volume(), a.volume() - both.volume());
            }
        }
    }
}
