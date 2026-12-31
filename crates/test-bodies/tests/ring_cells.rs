//! The ring cell oracle against cases worked out by hand.

use std::f64::consts::PI;
use test_bodies::ring_cells::RingCells;

fn ring(radii: [u32; 2], sectors: [u32; 2], heights: [i32; 2]) -> RingCells {
    RingCells::sector(radii, sectors, heights)
}

const ALL: [u32; 2] = [0, 12];

#[track_caller]
fn assert_measures(cells: &RingCells, volume: f64, area: f64) {
    let found = [cells.volume(), cells.area()];
    assert!(
        (found[0] - volume).abs() < 1e-9 && (found[1] - area).abs() < 1e-9,
        "{found:?} not [{volume}, {area}]"
    );
}

#[test]
fn a_disc_a_ring_and_a_quarter_have_their_volumes_and_areas() {
    assert_measures(&ring([0, 2], ALL, [0, 3]), 12.0 * PI, 20.0 * PI);
    assert_measures(&ring([2, 3], ALL, [0, 2]), 10.0 * PI, 30.0 * PI);
    assert_measures(&ring([0, 2], [0, 3], [0, 3]), 3.0 * PI, 5.0 * PI + 12.0);
    assert_measures(&ring([0, 2], [10, 3], [-1, 2]), 3.0 * PI, 5.0 * PI + 12.0);
    assert!(ring([2, 2], ALL, [0, 2]).is_empty());
}

#[test]
fn the_two_in_either_and_in_both_are_the_two() {
    let a = ring([0, 2], [0, 5], [0, 3]);
    let b = ring([1, 3], [3, 6], [1, 4]);
    let both = a.intersection(&b);
    let either = a.union(&b);
    assert!(!both.is_empty());
    let sum = a.volume() + b.volume();
    assert!((either.volume() + both.volume() - sum).abs() < 1e-9);
    let less = a.difference(&b);
    assert!((less.volume() + both.volume() - a.volume()).abs() < 1e-9);
}

#[test]
fn parts_that_meet_in_a_line_or_a_point_touch() {
    let wedge = ring([0, 2], [0, 2], [0, 3]);
    assert!(!wedge.touches_itself());
    // Only the axis is shared.
    assert!(wedge.union(&ring([0, 2], [4, 2], [0, 3])).touches_itself());
    // Side by side, they are one wedge.
    assert!(!wedge.union(&ring([0, 2], [2, 2], [0, 3])).touches_itself());

    let low = ring([2, 3], [0, 3], [2, 3]);
    // Only the corners at radius 2, height 3, three sectors round, are shared.
    assert!(low.union(&ring([0, 2], [3, 3], [3, 5])).touches_itself());
    // An arc of the circle of radius 2 at height 3 is shared.
    assert!(low.union(&ring([0, 2], [0, 3], [3, 5])).touches_itself());
    // Clear of one another.
    assert!(!low.union(&ring([0, 2], [4, 3], [3, 5])).touches_itself());

    // Two gaps inside a drum that share only a corner.
    let drum = ring([0, 3], ALL, [0, 3]);
    let one_gap = drum.difference(&ring([1, 2], [0, 1], [0, 1]));
    assert!(!one_gap.touches_itself());
    let two_gaps = one_gap.difference(&ring([2, 3], [1, 1], [1, 2]));
    assert!(two_gaps.touches_itself());
}

#[test]
fn a_gap_that_is_closed_in_is_a_cavity() {
    let drum = ring([0, 3], ALL, [0, 3]);
    assert!(!drum.has_cavity());
    let hollow = drum.difference(&ring([1, 2], ALL, [1, 2]));
    assert!(hollow.has_cavity() && !hollow.touches_itself());
    let pocket = drum.difference(&ring([0, 1], [0, 3], [1, 2]));
    assert!(pocket.has_cavity());
    // Open at the top, at the bottom and at the side.
    for (radii, heights) in [([1, 2], [1, 3]), ([0, 1], [0, 2]), ([1, 3], [1, 2])] {
        assert!(!drum.difference(&ring(radii, ALL, heights)).has_cavity());
    }
}
