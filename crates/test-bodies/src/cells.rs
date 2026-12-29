//! Solids made of unit cells, for checking booleans of boxes without a kernel.
//!
//! An axis-aligned box with whole-number corners is a set of unit cells, so a
//! boolean of such boxes is a set operation on cells, and counting gives the
//! exact volume, area, lumps, cavities and genus, and whether the result is
//! manifold. See docs/drafts/phase-5.md section 6. Nothing here uses the
//! modeller.
//!
//! Cell `[i, j, k]` is the unit cube from `(i, j, k)` to `(i + 1, j + 1, k + 1)`.
//! Two cells are connected when they share a face, inside a solid and outside
//! it alike: two cubes that share only an edge are two lumps, and the solid is
//! not manifold.

use std::collections::{BTreeSet, VecDeque};

/// A cell's lowest corner.
pub type Cell = [i32; 3];

type Point = [i64; 3];

const FACES: [Point; 6] = [
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
];

/// A finite set of unit cells: a solid, possibly empty, possibly non-manifold.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Cells {
    pub(crate) cells: BTreeSet<Point>,
}

impl Cells {
    /// The box from corner `lo` to corner `hi`: the cells with `lo <= i < hi`
    /// on every axis. Empty if `hi <= lo` on any axis.
    pub fn block(lo: Cell, hi: Cell) -> Self {
        let mut cells = BTreeSet::new();
        for x in lo[0]..hi[0] {
            for y in lo[1]..hi[1] {
                for z in lo[2]..hi[2] {
                    cells.insert(widen([x, y, z]));
                }
            }
        }
        Self { cells }
    }

    /// Whether `cell` is in the set.
    pub fn contains(&self, cell: Cell) -> bool {
        self.cells.contains(&widen(cell))
    }

    /// Whether the set has no cells.
    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// The cells in `self` or `other`.
    pub fn union(&self, other: &Self) -> Self {
        let cells = self.cells.union(&other.cells).copied().collect();
        Self { cells }
    }

    /// The cells in both `self` and `other`.
    pub fn intersection(&self, other: &Self) -> Self {
        let cells = self.cells.intersection(&other.cells).copied().collect();
        Self { cells }
    }

    /// The cells of `self` that are not in `other`.
    pub fn difference(&self, other: &Self) -> Self {
        let cells = self.cells.difference(&other.cells).copied().collect();
        Self { cells }
    }

    /// The number of cells.
    pub fn volume(&self) -> usize {
        self.cells.len()
    }

    /// The number of unit squares between a cell inside and one outside.
    pub fn area(&self) -> usize {
        self.cells
            .iter()
            .flat_map(|&c| FACES.map(|step| add(c, step)))
            .filter(|c| !self.cells.contains(c))
            .count()
    }

    /// The number of face-connected pieces.
    pub fn lumps(&self) -> usize {
        components(&self.cells, face_neighbours).len()
    }

    /// The number of face-connected pieces of the outside that cannot reach
    /// infinity. Its cost grows with the volume of the bounding box.
    pub fn cavities(&self) -> usize {
        let Some((lo, hi)) = self.bounds() else {
            return 0;
        };
        let (lo, hi) = (add(lo, [-1; 3]), add(hi, [1; 3]));
        let mut outside = BTreeSet::new();
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    if !self.cells.contains(&[x, y, z]) {
                        outside.insert([x, y, z]);
                    }
                }
            }
        }
        let on_rim = |c: &Point| (0..3).any(|a| c[a] == lo[a] || c[a] == hi[a]);
        components(&outside, face_neighbours)
            .iter()
            .filter(|piece| !piece.iter().any(on_rim))
            .count()
    }

    /// V − E + F of the boundary, as squares, their edges and their corners.
    /// An edge or corner where the boundary touches itself counts once.
    pub fn boundary_euler(&self) -> i64 {
        let squares = self.area();
        let mut edges = BTreeSet::new();
        let mut corners = BTreeSet::new();
        for &c in &self.cells {
            for dx in 0..2 {
                for dy in 0..2 {
                    for dz in 0..2 {
                        let corner = add(c, [dx, dy, dz]);
                        corners.insert(corner);
                        for axis in 0..3 {
                            if [dx, dy, dz][axis] == 0 {
                                edges.insert((axis, corner));
                            }
                        }
                    }
                }
            }
        }
        let edges = edges
            .iter()
            .filter(|&&(axis, at)| mixed(self.around_edge(axis, at), 4))
            .count();
        let corners = corners
            .iter()
            .filter(|&&at| mixed(self.octants(at), 8))
            .count();
        signed(corners) - signed(edges) + signed(squares)
    }

    /// Whether the boundary is a surface: at every corner, the cells inside
    /// round it are face-connected among themselves, and so are those outside.
    /// This also catches two cells, or two gaps, that meet at an edge.
    pub fn is_manifold(&self) -> bool {
        let corners: BTreeSet<Point> = self
            .cells
            .iter()
            .flat_map(|&c| (0..8).map(move |i| add(c, octant(i))))
            .collect();
        corners.iter().all(|&at| {
            let inside = self.octants(at);
            linked(inside) && linked(!inside)
        })
    }

    /// The total genus of the boundary's surfaces, or `None` if it is not
    /// manifold. Each lump's outer surface and each cavity is one closed
    /// surface, and their Euler characteristics sum to
    /// [`boundary_euler`](Self::boundary_euler).
    pub fn genus(&self) -> Option<usize> {
        if !self.is_manifold() {
            return None;
        }
        let shells = signed(self.lumps()) + signed(self.cavities());
        let twice = 2 * shells - self.boundary_euler();
        usize::try_from(twice / 2).ok()
    }

    fn bounds(&self) -> Option<(Point, Point)> {
        let first = *self.cells.first()?;
        Some(self.cells.iter().fold((first, first), |(lo, hi), c| {
            (
                [0, 1, 2].map(|a| lo[a].min(c[a])),
                [0, 1, 2].map(|a| hi[a].max(c[a])),
            )
        }))
    }

    /// Which of the eight cells round corner `at` are inside, one bit each,
    /// bit `i` for the cell [`octant(i)`](octant) below it.
    fn octants(&self, at: Point) -> u8 {
        (0..8)
            .filter(|&i| self.cells.contains(&add(at, add(octant(i), [-1; 3]))))
            .fold(0, |bits, i| bits | 1 << i)
    }

    /// Which of the four cells round the unit edge from `at` along `axis` are
    /// inside.
    fn around_edge(&self, axis: usize, at: Point) -> u8 {
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        (0..4)
            .filter(|&i| {
                let mut cell = at;
                cell[b] -= i & 1;
                cell[c] -= i >> 1;
                self.cells.contains(&cell)
            })
            .fold(0, |bits, i| bits | 1 << i)
    }
}

fn widen(cell: Cell) -> Point {
    cell.map(i64::from)
}

fn add(a: Point, b: Point) -> Point {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// A count as `i64`. Counts are bounded by the number of cells in memory, far
/// below `i64::MAX`, so the cast cannot wrap.
pub(crate) fn signed(n: usize) -> i64 {
    n as i64
}

/// The offset of octant `i`: bit 0 is x, bit 1 is y, bit 2 is z.
fn octant(i: i64) -> Point {
    [i & 1, (i >> 1) & 1, (i >> 2) & 1]
}

/// Whether some but not all of `count` bits are set.
fn mixed(bits: u8, count: u32) -> bool {
    (1..count).contains(&bits.count_ones())
}

/// Whether the octants set in `bits` are face-connected within the 2 × 2 × 2
/// block. Two octants share a face when their indices differ in one bit.
fn linked(bits: u8) -> bool {
    let Some(start) = (0..8).find(|i| bits & 1 << i != 0) else {
        return true;
    };
    let mut reached = 1u8 << start;
    let mut queue = vec![start];
    while let Some(i) = queue.pop() {
        for axis in 0..3 {
            let j = i ^ 1 << axis;
            if bits & 1 << j != 0 && reached & 1 << j == 0 {
                reached |= 1 << j;
                queue.push(j);
            }
        }
    }
    reached == bits
}

fn face_neighbours(c: Point) -> [Point; 6] {
    FACES.map(|step| add(c, step))
}

/// The pieces of `set` that are connected through `neighbours`.
pub(crate) fn components<T: Copy + Ord, N: IntoIterator<Item = T>>(
    set: &BTreeSet<T>,
    neighbours: impl Fn(T) -> N,
) -> Vec<Vec<T>> {
    let mut seen = BTreeSet::new();
    let mut pieces = Vec::new();
    for &start in set {
        if !seen.insert(start) {
            continue;
        }
        let mut piece = vec![start];
        let mut queue = VecDeque::from([start]);
        while let Some(c) = queue.pop_front() {
            for next in neighbours(c) {
                if set.contains(&next) && seen.insert(next) {
                    piece.push(next);
                    queue.push_back(next);
                }
            }
        }
        pieces.push(piece);
    }
    pieces
}
