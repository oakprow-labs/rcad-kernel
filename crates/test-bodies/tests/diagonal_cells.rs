//! The diagonal-cell oracle against solids counted by hand, and against the
//! cell oracle for every relation of two boxes.

use std::f64::consts::SQRT_2;

use test_bodies::cells::Cells;
use test_bodies::diagonal_cells::{DiagonalCells, PrismError};

use crate::cells::RELATIONS;

/// Cross-sections are `[x, z]` corners, and the prism runs along y.
fn prism(corners: &[[i32; 2]], from: i32, to: i32) -> DiagonalCells {
    DiagonalCells::prism(corners, from, to).expect("edges at multiples of 45 degrees")
}

const DIAMOND: [[i32; 2]; 4] = [[4, 8], [6, 10], [4, 12], [2, 10]];

struct Counts {
    volume: f64,
    area: f64,
    lumps: usize,
    euler: i64,
    manifold: bool,
}

#[track_caller]
fn assert_counts(solid: &DiagonalCells, expected: Counts) {
    assert_eq!(solid.volume(), expected.volume, "volume");
    assert_eq!(solid.area(), expected.area, "area");
    assert_eq!(solid.lumps(), expected.lumps, "lumps");
    assert_eq!(
        solid.boundary_euler(),
        expected.euler,
        "boundary Euler characteristic"
    );
    assert_eq!(solid.is_manifold(), expected.manifold, "manifold");
}

#[test]
fn the_empty_solid_of_quarters_has_nothing() {
    let empty = DiagonalCells::default();
    assert!(empty.is_empty());
    let expected = Counts {
        volume: 0.0,
        area: 0.0,
        lumps: 0,
        euler: 0,
        manifold: true,
    };
    assert_counts(&empty, expected);
}

#[test]
fn a_square_prism_on_its_diagonal_is_counted() {
    let solid = prism(&DIAMOND, 2, 6);
    assert_eq!(solid.quarters(), 128);
    let expected = Counts {
        volume: 32.0,
        area: 16.0 + 32.0 * SQRT_2,
        lumps: 1,
        euler: 2,
        manifold: true,
    };
    assert_counts(&solid, expected);
}

#[test]
fn a_triangular_prism_is_counted() {
    let solid = prism(&[[4, 8], [2, 6], [6, 6]], 0, 8);
    let expected = Counts {
        volume: 32.0,
        area: 40.0 + 32.0 * SQRT_2,
        lumps: 1,
        euler: 2,
        manifold: true,
    };
    assert_counts(&solid, expected);
}

/// The square `[0, 1]` cut along one diagonal and then the other leaves the
/// quarter against each side.
fn quarter_low_x() -> DiagonalCells {
    prism(&[[0, 0], [1, 1], [0, 1]], 0, 1).intersection(&prism(&[[0, 0], [1, 0], [0, 1]], 0, 1))
}

fn quarter_high_x() -> DiagonalCells {
    prism(&[[0, 0], [1, 0], [1, 1]], 0, 1).intersection(&prism(&[[1, 0], [1, 1], [0, 1]], 0, 1))
}

#[test]
fn one_quarter_is_a_triangular_prism() {
    for quarter in [quarter_low_x(), quarter_high_x()] {
        assert_eq!(quarter.quarters(), 1);
        let expected = Counts {
            volume: 0.25,
            area: 1.5 + SQRT_2,
            lumps: 1,
            euler: 2,
            manifold: true,
        };
        assert_counts(&quarter, expected);
    }
}

#[test]
fn opposite_quarters_of_a_cell_share_only_a_line() {
    let expected = Counts {
        volume: 0.5,
        area: 3.0 + 2.0 * SQRT_2,
        lumps: 2,
        euler: 3,
        manifold: false,
    };
    assert_counts(&quarter_low_x().union(&quarter_high_x()), expected);
}

#[test]
fn prisms_that_share_only_an_edge_are_not_manifold() {
    let other = [[8, 8], [10, 10], [8, 12], [6, 10]];
    let solid = prism(&DIAMOND, 2, 6).union(&prism(&other, 2, 6));
    let expected = Counts {
        volume: 64.0,
        area: 32.0 + 64.0 * SQRT_2,
        lumps: 2,
        euler: 3,
        manifold: false,
    };
    assert_counts(&solid, expected);
}

#[test]
fn prisms_that_share_only_a_corner_are_not_manifold() {
    let other = [[8, 8], [10, 10], [8, 12], [6, 10]];
    let solid = prism(&DIAMOND, 2, 6).union(&prism(&other, 6, 10));
    let expected = Counts {
        volume: 64.0,
        area: 32.0 + 64.0 * SQRT_2,
        lumps: 2,
        euler: 3,
        manifold: false,
    };
    assert_counts(&solid, expected);
}

// The squares on the two sides of a corner are found for a corner at zero and
// below it as for one above.
#[test]
fn a_shared_corner_at_zero_or_below_is_not_manifold() {
    for x in [0, -4] {
        let moved = |corners: [[i32; 2]; 4]| corners.map(|[a, z]| [a - 6 + x, z - 10 + x]);
        let other = [[8, 8], [10, 10], [8, 12], [6, 10]];
        let solid = prism(&moved(DIAMOND), 2, 6).union(&prism(&moved(other), 6, 10));
        let expected = Counts {
            volume: 64.0,
            area: 32.0 + 64.0 * SQRT_2,
            lumps: 2,
            euler: 3,
            manifold: false,
        };
        assert_counts(&solid, expected);
    }
}

/// Two hollows that share one corner. Inside the solid the quarters round that
/// corner are still connected; only those of the hollows are not. The outer
/// sphere and one for each hollow give 6, and the shared corner takes 1 away.
#[test]
fn hollows_that_touch_at_a_corner_are_not_manifold() {
    let block = prism(&[[0, 6], [12, 6], [12, 14], [0, 14]], 2, 10);
    let low = prism(&DIAMOND, 3, 6);
    let high = prism(&[[8, 8], [10, 10], [8, 12], [6, 10]], 6, 9);
    assert!(block.difference(&low).is_manifold());
    assert!(block.difference(&high).is_manifold());
    let expected = Counts {
        volume: 720.0,
        area: 544.0 + 48.0 * SQRT_2,
        lumps: 1,
        euler: 5,
        manifold: false,
    };
    assert_counts(&block.difference(&low).difference(&high), expected);
}

fn cube_of_eight() -> DiagonalCells {
    DiagonalCells::block([0, 0, 0], [8, 8, 8])
}

/// A diamond half sunk in the top of a cube: the three operations.
#[test]
fn a_prism_half_in_a_cube_is_counted() {
    let a = cube_of_eight();
    let b = prism(&[[2, 8], [4, 10], [6, 8], [4, 6]], 2, 6);
    let sphere = |volume, area| Counts {
        volume,
        area,
        lumps: 1,
        euler: 2,
        manifold: true,
    };
    let outer = 376.0 + 16.0 * SQRT_2;
    let half = 24.0 + 16.0 * SQRT_2;
    assert_counts(&a.union(&b), sphere(528.0, outer));
    assert_counts(&a.difference(&b), sphere(496.0, outer));
    assert_counts(&a.intersection(&b), sphere(16.0, half));
    assert_counts(&b.difference(&a), sphere(16.0, half));
}

/// A ridge under the top of a cube, its crest in the top, longer than the cube.
/// Taking it away leaves a tunnel that touches the top along a line. The ring
/// round the tunnel would give 0; the crest and the line in the top are one, and
/// their ends are one already, which adds 1.
#[test]
fn a_tunnel_that_touches_a_face_is_not_manifold() {
    let a = cube_of_eight();
    let b = prism(&[[4, 8], [2, 6], [6, 6]], -1, 9);
    let tunnel = Counts {
        volume: 480.0,
        area: 384.0 - 8.0 + 32.0 + 32.0 * SQRT_2,
        lumps: 1,
        euler: 1,
        manifold: false,
    };
    assert_counts(&a.difference(&b), tunnel);
    let ends = b.difference(&a);
    assert_eq!((ends.volume(), ends.lumps()), (8.0, 2));
    assert!(ends.is_manifold());
    assert_eq!(a.union(&b).volume(), 520.0);
    assert_eq!(a.intersection(&b).volume(), 32.0);
}

#[test]
fn either_way_round_the_corners_give_the_same_prism() {
    let mut back = DIAMOND;
    back.reverse();
    assert_eq!(prism(&back, 2, 6), prism(&DIAMOND, 2, 6));
}

#[test]
fn a_rectangular_prism_is_a_block() {
    let corners = [[-3, -2], [1, -2], [1, 2], [-3, 2]];
    assert_eq!(
        prism(&corners, -1, 2),
        DiagonalCells::block([-3, -1, -2], [1, 2, 2])
    );
}

#[test]
fn a_prism_with_no_length_or_no_corners_is_empty() {
    assert!(prism(&DIAMOND, 2, 2).is_empty());
    assert!(prism(&DIAMOND, 6, 2).is_empty());
    assert!(prism(&[], 0, 1).is_empty());
    assert_eq!(prism(&DIAMOND, 2, 3).volume(), 8.0);
}

/// An edge is along an axis or at 45 degrees; one unit off either is refused,
/// the closing edge too.
#[test]
fn an_edge_at_another_slope_is_refused() {
    for to in [[4, 3], [4, 5], [4, 1], [1, 4]] {
        let corners = [[0, 0], to, [0, 8]];
        assert_eq!(
            DiagonalCells::prism(&corners, 0, 1),
            Err(PrismError::Slope { from: [0, 0], to }),
            "{to:?}"
        );
    }
    assert_eq!(
        DiagonalCells::prism(&[[0, 0], [4, 0], [4, 3]], 0, 1),
        Err(PrismError::Slope {
            from: [4, 3],
            to: [0, 0]
        })
    );
}

#[track_caller]
fn assert_agrees(quarters: &DiagonalCells, cells: &Cells) {
    assert_eq!(quarters.quarters(), 4 * cells.volume(), "quarters");
    assert_eq!(quarters.volume(), cells.volume() as f64, "volume");
    assert_eq!(quarters.area(), cells.area() as f64, "area");
    assert_eq!(quarters.lumps(), cells.lumps(), "lumps");
    assert_eq!(
        quarters.boundary_euler(),
        cells.boundary_euler(),
        "boundary Euler characteristic"
    );
    assert_eq!(quarters.is_manifold(), cells.is_manifold(), "manifold");
}

#[test]
fn every_pair_of_boxes_agrees_with_the_cells() {
    let (lo, hi) = ([2, 2, 2], [5, 5, 5]);
    let (a, a_cells) = (DiagonalCells::block(lo, hi), Cells::block(lo, hi));
    for x in RELATIONS {
        for y in RELATIONS {
            for z in RELATIONS {
                let (lo, hi) = ([x.0, y.0, z.0], [x.1, y.1, z.1]);
                let (b, b_cells) = (DiagonalCells::block(lo, hi), Cells::block(lo, hi));
                assert_agrees(&b, &b_cells);
                assert_agrees(&a.union(&b), &a_cells.union(&b_cells));
                assert_agrees(&a.intersection(&b), &a_cells.intersection(&b_cells));
                assert_agrees(&a.difference(&b), &a_cells.difference(&b_cells));
                assert_agrees(&b.difference(&a), &b_cells.difference(&a_cells));
            }
        }
    }
}
