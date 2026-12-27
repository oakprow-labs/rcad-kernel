use crate::{GeometryError, Point2, Point3, Vector2, Vector3};
use std::fmt;

/// The highest derivative order any curve or surface can be asked for.
///
/// Storage grows with the order, so an unchecked one could exhaust memory,
/// which aborts the process instead of returning an error. The value is a
/// generous round number: continuity needs order 2.
pub const MAX_DERIVATIVE_ORDER: usize = 16;

fn check_order(requested: usize) -> Result<(), GeometryError> {
    if requested > MAX_DERIVATIVE_ORDER {
        return Err(GeometryError::UnsupportedDerivativeOrder {
            requested,
            max: MAX_DERIVATIVE_ORDER,
        });
    }
    Ok(())
}

/// The derivative vectors, held in place while there are at most two, as many
/// as a surface has to order 1 and a curve to order 2: shapes are asked for
/// those far more often than for any higher order, and a list on the heap for
/// each costs more than the shape does.
#[derive(Clone)]
enum Vectors<V> {
    Few([V; 2], usize),
    Many(Vec<V>),
}

impl<V: Copy> Vectors<V> {
    /// `derivative(k)` for each `k` in `1..=order`, ascending.
    ///
    /// Written out, with no iterator, for the orders held in place: they are
    /// asked for in the innermost loops, in builds that inline little.
    fn of_curve(order: usize, zero: V, mut derivative: impl FnMut(usize) -> V) -> Self {
        match order {
            0 => Self::Few([zero; 2], 0),
            1 => Self::Few([derivative(1), zero], 1),
            2 => Self::Few([derivative(1), derivative(2)], 2),
            _ => Self::Many((1..=order).map(derivative).collect()),
        }
    }

    fn as_slice(&self) -> &[V] {
        match self {
            Self::Few(few, len) => &few[..*len],
            Self::Many(many) => many,
        }
    }
}

impl<V: Copy + PartialEq> PartialEq for Vectors<V> {
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl<V: Copy + fmt::Debug> fmt::Debug for Vectors<V> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.as_slice().fmt(f)
    }
}

/// A curve's position and derivatives at one parameter value.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveDerivatives {
    point: Point3,
    /// Order `k` is at index `k - 1`.
    vectors: Vectors<Vector3>,
}

impl CurveDerivatives {
    /// Calls `derivative(k)` for each `k` in `1..=order`, ascending.
    ///
    /// Fails if `order` is above [`MAX_DERIVATIVE_ORDER`].
    pub fn from_fn(
        point: Point3,
        order: usize,
        derivative: impl FnMut(usize) -> Vector3,
    ) -> Result<Self, GeometryError> {
        check_order(order)?;
        Ok(Self {
            point,
            vectors: Vectors::of_curve(order, Vector3::ZERO, derivative),
        })
    }

    pub fn point(&self) -> Point3 {
        self.point
    }

    /// The `k`-th derivative, or `None` if `k` is zero (see
    /// [`point`](Self::point)) or above the order that was computed.
    pub fn get(&self, k: usize) -> Option<Vector3> {
        self.vectors.as_slice().get(k.checked_sub(1)?).copied()
    }
}

/// A parameter-space curve's position and derivatives at one parameter value.
#[derive(Debug, Clone, PartialEq)]
pub struct Curve2Derivatives {
    point: Point2,
    /// Order `k` is at index `k - 1`.
    vectors: Vectors<Vector2>,
}

impl Curve2Derivatives {
    /// Calls `derivative(k)` for each `k` in `1..=order`, ascending.
    ///
    /// Fails if `order` is above [`MAX_DERIVATIVE_ORDER`].
    pub fn from_fn(
        point: Point2,
        order: usize,
        derivative: impl FnMut(usize) -> Vector2,
    ) -> Result<Self, GeometryError> {
        check_order(order)?;
        Ok(Self {
            point,
            vectors: Vectors::of_curve(order, Vector2::ZERO, derivative),
        })
    }

    pub fn point(&self) -> Point2 {
        self.point
    }

    /// The `k`-th derivative, or `None` if `k` is zero (see
    /// [`point`](Self::point)) or above the order that was computed.
    pub fn get(&self, k: usize) -> Option<Vector2> {
        self.vectors.as_slice().get(k.checked_sub(1)?).copied()
    }
}

/// A surface's position and partial derivatives at one `(u, v)`.
///
/// Holds every partial of *total* order up to the one requested, so order 2
/// means `S_u`, `S_v`, `S_uu`, `S_uv` and `S_vv`.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceDerivatives {
    point: Point3,
    order: usize,
    /// Grouped by total order, then ascending in `v` order: `S_u, S_v, S_uu,
    /// S_uv, S_vv, ...`
    vectors: Vectors<Vector3>,
}

impl SurfaceDerivatives {
    /// Calls `partial(i, j)` for each `1 <= i + j <= order`, where `i` counts
    /// differentiations in `u` and `j` in `v`.
    ///
    /// Fails if `order` is above [`MAX_DERIVATIVE_ORDER`].
    pub fn from_fn(
        point: Point3,
        order: usize,
        mut partial: impl FnMut(usize, usize) -> Vector3,
    ) -> Result<Self, GeometryError> {
        check_order(order)?;
        let vectors = match order {
            0 => Vectors::Few([Vector3::ZERO; 2], 0),
            1 => Vectors::Few([partial(1, 0), partial(0, 1)], 2),
            _ => {
                // `total + 1` of each total order from 1 to `order`.
                let mut many = Vec::with_capacity(order * (order + 3) / 2);
                for total in 1..=order {
                    for j in 0..=total {
                        many.push(partial(total - j, j));
                    }
                }
                Vectors::Many(many)
            }
        };
        Ok(Self {
            point,
            order,
            vectors,
        })
    }

    pub fn point(&self) -> Point3 {
        self.point
    }

    /// The partial taken `i` times in `u` and `j` times in `v`, or `None` if
    /// both are zero (see [`point`](Self::point)) or `i + j` is above the
    /// order that was computed.
    pub fn get(&self, i: usize, j: usize) -> Option<Vector3> {
        let total = i.checked_add(j)?;
        if total == 0 || total > self.order {
            return None;
        }
        // Total orders 1..total occupy 2 + 3 + ... + total slots.
        let group_start = total * (total + 1) / 2 - 1;
        self.vectors.as_slice().get(group_start + j).copied()
    }
}
