//! Solids made of quarter cells, for checking booleans with slanted faces
//! without a kernel.
//!
//! A unit cell of [`cells`](crate::cells), cut by both diagonals of its x-z
//! square, is four triangular prisms of unit length along y. A solid whose
//! cross-section in x and z has whole-number corners, and edges along the axes
//! or at 45 degrees to them, is a set of such quarters, so a boolean of such
//! solids is a set operation, and counting gives its volume, area, lumps and
//! Euler characteristic, and whether it is manifold. Nothing here uses the
//! modeller.
//!
//! As with cells, two quarters are connected when they share a face, inside a
//! solid and outside it alike.

use std::collections::BTreeSet;
use std::f64::consts::FRAC_1_SQRT_2;
use std::fmt;

use crate::cells::{Cell, Cells, components, signed};

/// A point with x and z doubled, so that the centre of a square is whole.
type Vertex = [i64; 3];

/// The corners of a square from its lowest, x and z doubled. Side `s` runs from
/// corner `s` to corner `s + 1`: low z, high x, high z, low x.
const CORNERS: [[i64; 2]; 4] = [[0, 0], [2, 0], [2, 2], [0, 2]];

/// The step in x and z to the square across each side.
const ACROSS: [[i64; 2]; 4] = [[0, -1], [1, 0], [0, 1], [-1, 0]];

/// The quarter of the cell with lowest corner `at` that stands on `side`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Quarter {
    at: [i64; 3],
    side: usize,
}

#[derive(Clone, Copy)]
enum Shape {
    /// A triangle across y, of area 1/4.
    Cap,
    /// The unit square on the cell's side.
    Side,
    /// Half a diagonal long and one unit wide, of area √2/2.
    Slant,
}

struct Face {
    shape: Shape,
    /// The quarter on the other side.
    next: Quarter,
    /// The corners in order round the face.
    ring: Vec<Vertex>,
}

impl Quarter {
    fn faces(self) -> [Face; 5] {
        let Self {
            at: [x, y, z],
            side,
        } = self;
        let corner = |k: usize, y: i64| {
            let [dx, dz] = CORNERS[k % 4];
            [2 * x + dx, y, 2 * z + dz]
        };
        let centre = |y: i64| [2 * x + 1, y, 2 * z + 1];
        let slant = |k: usize, turn: usize| Face {
            shape: Shape::Slant,
            next: Self {
                at: self.at,
                side: (side + turn) % 4,
            },
            ring: vec![centre(y), corner(k, y), corner(k, y + 1), centre(y + 1)],
        };
        let cap = |end: i64, next: i64| Face {
            shape: Shape::Cap,
            next: Self {
                at: [x, next, z],
                side,
            },
            ring: vec![centre(end), corner(side, end), corner(side + 1, end)],
        };
        let [dx, dz] = ACROSS[side];
        let across = Face {
            shape: Shape::Side,
            next: Self {
                at: [x + dx, y, z + dz],
                side: (side + 2) % 4,
            },
            ring: vec![
                corner(side, y),
                corner(side + 1, y),
                corner(side + 1, y + 1),
                corner(side, y + 1),
            ],
        };
        [
            across,
            slant(side + 1, 1),
            slant(side, 3),
            cap(y, y - 1),
            cap(y + 1, y + 1),
        ]
    }

    fn neighbours(self) -> [Self; 5] {
        self.faces().map(|face| face.next)
    }

    /// Every quarter, in a solid or not, that has `vertex` as a corner.
    fn around(vertex: Vertex) -> BTreeSet<Self> {
        let [x, y, z] = vertex;
        let squares = |doubled: i64| [(doubled - 1).div_euclid(2), doubled.div_euclid(2)];
        let mut around = BTreeSet::new();
        for i in squares(x) {
            for j in [y - 1, y] {
                for k in squares(z) {
                    for side in 0..4 {
                        let quarter = Self {
                            at: [i, j, k],
                            side,
                        };
                        if quarter.faces().iter().any(|f| f.ring.contains(&vertex)) {
                            around.insert(quarter);
                        }
                    }
                }
            }
        }
        around
    }
}

/// Why [`DiagonalCells::prism`] could not make a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PrismError {
    /// An edge of the cross-section, in x and z, is neither along an axis nor
    /// at 45 degrees to them.
    Slope { from: [i32; 2], to: [i32; 2] },
}

impl fmt::Display for PrismError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Slope { from, to } = self;
        write!(
            f,
            "the edge from {from:?} to {to:?} is not at a multiple of 45 degrees"
        )
    }
}

impl std::error::Error for PrismError {}

/// A finite set of quarter cells: a solid, possibly empty, possibly
/// non-manifold.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DiagonalCells {
    quarters: BTreeSet<Quarter>,
}

impl DiagonalCells {
    /// The box of [`Cells::block`], every cell whole.
    pub fn block(lo: Cell, hi: Cell) -> Self {
        let quarters = Cells::block(lo, hi)
            .cells
            .into_iter()
            .flat_map(|at| (0..4).map(move |side| Quarter { at, side }))
            .collect();
        Self { quarters }
    }

    /// The prism from `y = from` to `y = to` on the polygon with these `[x, z]`
    /// corners, in either order. Empty if `to <= from`. A polygon that crosses
    /// itself holds what is inside it an odd number of times.
    pub fn prism(corners: &[[i32; 2]], from: i32, to: i32) -> Result<Self, PrismError> {
        let edges = || corners.iter().zip(corners.iter().cycle().skip(1));
        for (&a, &b) in edges() {
            let [dx, dz] = [0, 1].map(|i| i64::from(b[i]) - i64::from(a[i]));
            if dx != 0 && dz != 0 && dx.abs() != dz.abs() {
                return Err(PrismError::Slope { from: a, to: b });
            }
        }
        // In sixths of a unit, the centroid of every quarter is whole and on no
        // edge, so whether it is inside is exact.
        let inside = |px: i64, pz: i64| {
            edges().fold(false, |inside, (a, b)| {
                let [ax, az] = a.map(|v| 6 * i64::from(v));
                let [bx, bz] = b.map(|v| 6 * i64::from(v));
                let crosses =
                    (az > pz) != (bz > pz) && ax + (pz - az) * ((bx - ax) / (bz - az)) > px;
                inside != crosses
            })
        };
        let span = |axis: usize| {
            let values = corners.iter().map(move |c| i64::from(c[axis]));
            values.clone().min().unwrap_or(0)..values.max().unwrap_or(0)
        };
        let mut quarters = BTreeSet::new();
        for x in span(0) {
            for z in span(1) {
                for (side, [dx, dz]) in ACROSS.into_iter().enumerate() {
                    if inside(6 * x + 3 + 2 * dx, 6 * z + 3 + 2 * dz) {
                        quarters.extend((from..to).map(|y| Quarter {
                            at: [x, i64::from(y), z],
                            side,
                        }));
                    }
                }
            }
        }
        Ok(Self { quarters })
    }

    /// Whether the set has no quarters.
    pub fn is_empty(&self) -> bool {
        self.quarters.is_empty()
    }

    /// The quarters in `self` or `other`.
    pub fn union(&self, other: &Self) -> Self {
        let quarters = self.quarters.union(&other.quarters).copied().collect();
        Self { quarters }
    }

    /// The quarters in both `self` and `other`.
    pub fn intersection(&self, other: &Self) -> Self {
        let quarters = self.quarters.intersection(&other.quarters).copied();
        Self {
            quarters: quarters.collect(),
        }
    }

    /// The quarters of `self` that are not in `other`.
    pub fn difference(&self, other: &Self) -> Self {
        let quarters = self.quarters.difference(&other.quarters).copied().collect();
        Self { quarters }
    }

    /// The number of quarters.
    pub fn quarters(&self) -> usize {
        self.quarters.len()
    }

    /// A quarter of the number of quarters.
    pub fn volume(&self) -> f64 {
        self.quarters() as f64 / 4.0
    }

    /// The area of the faces between a quarter inside and one outside.
    pub fn area(&self) -> f64 {
        let (mut caps, mut sides, mut slants) = (0_usize, 0_usize, 0_usize);
        for face in self.boundary() {
            match face.shape {
                Shape::Cap => caps += 1,
                Shape::Side => sides += 1,
                Shape::Slant => slants += 1,
            }
        }
        sides as f64 + caps as f64 / 4.0 + slants as f64 * FRAC_1_SQRT_2
    }

    /// The number of face-connected pieces.
    pub fn lumps(&self) -> usize {
        components(&self.quarters, Quarter::neighbours).len()
    }

    /// V − E + F of the boundary, as the faces of its quarters, their edges and
    /// their corners. An edge or corner where the boundary touches itself
    /// counts once.
    pub fn boundary_euler(&self) -> i64 {
        let mut faces = 0;
        let mut edges = BTreeSet::new();
        let mut corners = BTreeSet::new();
        for Face { ring, .. } in self.boundary() {
            faces += 1;
            for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                edges.insert((a.min(b), a.max(b)));
                corners.insert(a);
            }
        }
        signed(corners.len()) - signed(edges.len()) + signed(faces)
    }

    /// Whether the boundary is a surface: at every corner, the quarters inside
    /// round it are face-connected among themselves, and so are those outside.
    pub fn is_manifold(&self) -> bool {
        let corners: BTreeSet<Vertex> = self.boundary().flat_map(|face| face.ring).collect();
        let linked = |set| components(&set, Quarter::neighbours).len() <= 1;
        corners.into_iter().all(|corner| {
            let (inside, outside) = Quarter::around(corner)
                .into_iter()
                .partition(|q| self.quarters.contains(q));
            linked(inside) && linked(outside)
        })
    }

    fn boundary(&self) -> impl Iterator<Item = Face> + '_ {
        self.quarters
            .iter()
            .flat_map(|q| q.faces())
            .filter(|face| !self.quarters.contains(&face.next))
    }
}
