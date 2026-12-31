//! Solids about one axis made of ring sector cells, for checking booleans of
//! drums, rings and wedges of them without a kernel. Nothing here uses the
//! modeller.
//!
//! Cell `[r, s, z]` is the part of the ring from radius `r` to `r + 1` that is in
//! sector `s` of [`SECTORS`], from height `z` to `z + 1`. A boolean of solids
//! made of such cells is a set operation on them, and counting gives the volume,
//! the area, whether the result has a cavity and whether it touches itself.

use std::collections::BTreeSet;
use std::f64::consts::PI;

/// The number of sectors in a full turn.
pub const SECTORS: u32 = 12;

type Cell = [i32; 3];

const TURN: i32 = SECTORS as i32;

/// A finite set of ring sector cells: a solid, possibly empty, possibly
/// non-manifold.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RingCells {
    cells: BTreeSet<Cell>,
}

impl RingCells {
    /// The cells from radius `radii[0]` to `radii[1]`, in `count` sectors from
    /// `first` on, going round, from height `heights[0]` to `heights[1]`. A
    /// `count` of [`SECTORS`] or more is the whole turn.
    pub fn sector(radii: [u32; 2], [first, count]: [u32; 2], heights: [i32; 2]) -> Self {
        let mut cells = BTreeSet::new();
        for r in radii[0]..radii[1] {
            for s in first..first + count.min(SECTORS) {
                for z in heights[0]..heights[1] {
                    cells.insert([r as i32, (s % SECTORS) as i32, z]);
                }
            }
        }
        Self { cells }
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

    /// Whether the set has no cells.
    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// The volume, for radii and heights in units.
    pub fn volume(&self) -> f64 {
        self.cells.iter().map(|&[r, ..]| flat(r)).sum()
    }

    /// The area of the sides between a cell inside and one outside.
    pub fn area(&self) -> f64 {
        let wall = |radius: i32| 2.0 * PI * f64::from(radius) / f64::from(SECTORS);
        let open = |cell: Cell| f64::from(u8::from(!self.cells.contains(&cell)));
        self.cells
            .iter()
            .map(|&[r, s, z]| {
                flat(r) * (open([r, s, z - 1]) + open([r, s, z + 1]))
                    + open([r, (s + TURN - 1) % TURN, z])
                    + open([r, (s + 1) % TURN, z])
                    + wall(r) * open([r - 1, s, z])
                    + wall(r + 1) * open([r + 1, s, z])
            })
            .sum()
    }

    /// Whether the boundary is not a surface: at some corner of a cell, the cells
    /// inside round it are not face-connected among themselves, or those outside
    /// are not. This finds two parts that meet only in an edge, in an arc, along
    /// the axis or at a point.
    pub fn touches_itself(&self) -> bool {
        let corners: BTreeSet<Cell> = self
            .cells
            .iter()
            .flat_map(|&[r, s, z]| {
                (0..8).map(move |i| {
                    let radius = r + (i & 1);
                    // The axis is one line, whatever the sector.
                    let turn = if radius == 0 {
                        0
                    } else {
                        (s + (i >> 1 & 1)) % TURN
                    };
                    [radius, turn, z + (i >> 2)]
                })
            })
            .collect();
        corners.into_iter().any(|corner| {
            let (inside, outside): (BTreeSet<Cell>, BTreeSet<Cell>) = round(corner)
                .into_iter()
                .partition(|cell| self.cells.contains(cell));
            [inside, outside].iter().any(|side| {
                side.first()
                    .is_some_and(|&from| reached(from, side).len() < side.len())
            })
        })
    }

    /// Whether some cell outside cannot be reached from far away through the
    /// sides of cells outside.
    pub fn has_cavity(&self) -> bool {
        let Some(far) = self.cells.iter().map(|&[r, ..]| r + 1).max() else {
            return false;
        };
        let heights = self.cells.iter().map(|&[.., z]| z);
        let (low, high) = heights.fold((i32::MAX, i32::MIN), |(low, high), z| {
            (low.min(z - 1), high.max(z + 1))
        });
        let mut outside = BTreeSet::new();
        for r in 0..=far {
            for s in 0..TURN {
                outside.extend((low..=high).map(|z| [r, s, z]));
            }
        }
        outside.retain(|cell| !self.cells.contains(cell));
        // No cell of the set is at `far`, and the ring there is in one piece and
        // meets the layers below and above the set.
        reached([far, 0, low], &outside).len() < outside.len()
    }
}

/// The area of a flat side of a cell at radius `r`, and so its volume.
fn flat(r: i32) -> f64 {
    PI * f64::from(2 * r + 1) / f64::from(SECTORS)
}

/// The cells round a corner `[radius, sector side, height]`.
fn round([radius, turn, height]: Cell) -> Vec<Cell> {
    let (rings, sectors) = if radius == 0 {
        (vec![0], (0..TURN).collect())
    } else {
        (
            vec![radius - 1, radius],
            vec![(turn + TURN - 1) % TURN, turn],
        )
    };
    let mut cells = Vec::new();
    for &r in &rings {
        for &s in &sectors {
            cells.extend([[r, s, height - 1], [r, s, height]]);
        }
    }
    cells
}

/// The cells of `among` that are face-connected to `from`, which is one of them.
fn reached(from: Cell, among: &BTreeSet<Cell>) -> BTreeSet<Cell> {
    let mut found = BTreeSet::from([from]);
    let mut next = vec![from];
    while let Some([r, s, z]) = next.pop() {
        for cell in [
            [r - 1, s, z],
            [r + 1, s, z],
            [r, (s + TURN - 1) % TURN, z],
            [r, (s + 1) % TURN, z],
            [r, s, z - 1],
            [r, s, z + 1],
        ] {
            if among.contains(&cell) && found.insert(cell) {
                next.push(cell);
            }
        }
    }
    found
}
