//! Joining the points that coincide, with the predicate of `validate()`.

use super::NewVertexError;
use crate::locate::widened;
use crate::{BooleanFault, EntityRef};
use geometry::{GeometryError, Point3};
use numeric::{Tolerance, coincident, within_or_at};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

/// A point where an edge meets a face, or a vertex of an operand.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Node {
    pub(super) at: Point3,
    /// The tolerance stored on the edge or vertex it is from.
    pub(super) stored: Option<f64>,
    /// The operand, 0 or 1, if this is a vertex of one.
    pub(super) old: Option<usize>,
    /// The entity of each operand that it is on.
    pub(super) of: [Option<EntityRef>; 2],
    /// The points besides `at` that a vertex made of this node must cover,
    /// each with the tolerance stored on what ends there.
    pub(super) reach: Vec<(Point3, Option<f64>)>,
}

/// Nodes that are one vertex.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Group {
    /// Indices into the nodes, ascending.
    pub(super) members: Vec<usize>,
    pub(super) at: Point3,
    pub(super) tolerance: Option<f64>,
}

/// The vertices that the nodes make, in the order of their positions.
///
/// Nodes are joined if they coincide as `validate` has it: strictly closer than
/// the larger of their tolerances. Every two nodes of a vertex must coincide.
///
/// A vertex takes the position of a vertex of the first operand, else of the
/// second, else the least of its points. Its tolerance covers every point its
/// members reach, and is at most the growth limit. Vertices of the two operands
/// must be more than the guard band apart.
pub(super) fn join(nodes: &[Node], tolerance: Tolerance) -> Result<Vec<Group>, NewVertexError> {
    let mut groups = Vec::new();
    for members in components(nodes, tolerance)? {
        let at = position(nodes, &members);
        let tolerance = covering(nodes, &members, at, tolerance)?;
        groups.push(Group {
            members,
            at,
            tolerance,
        });
    }
    groups.sort_by(|a, b| in_order(a.at, b.at));
    check_guard_band(nodes, &groups, tolerance)?;
    Ok(groups)
}

fn in_order(a: Point3, b: Point3) -> Ordering {
    a.x.total_cmp(&b.x)
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z))
}

fn array(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn overflow() -> NewVertexError {
    NewVertexError::Geometry(GeometryError::Overflow)
}

pub(super) fn coincide(a: Point3, b: Point3, at: Tolerance) -> Result<bool, NewVertexError> {
    coincident(array(a), array(b), at).ok_or_else(overflow)
}

fn root(parents: &mut [usize], mut i: usize) -> usize {
    while parents[i] != i {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    i
}

/// The nodes that are chained by coincidence, each chain checked for every pair.
fn components(nodes: &[Node], tolerance: Tolerance) -> Result<Vec<Vec<usize>>, NewVertexError> {
    let reach = nodes
        .iter()
        .map(|node| widened(tolerance, node.stored))
        .collect::<Result<Vec<_>, _>>()?;
    let widest = reach.iter().map(Tolerance::linear).fold(0.0, f64::max);
    let near = |i: usize, j: usize| {
        let wider = if reach[i].linear() >= reach[j].linear() {
            reach[i]
        } else {
            reach[j]
        };
        coincide(nodes[i].at, nodes[j].at, wider)
    };

    let mut order: Vec<usize> = (0..nodes.len()).collect();
    order.sort_by(|&i, &j| in_order(nodes[i].at, nodes[j].at));
    let mut parents: Vec<usize> = (0..nodes.len()).collect();
    for (k, &i) in order.iter().enumerate() {
        // Sorted by x, so a gap along x over every tolerance ends the search.
        for &j in order[k + 1..]
            .iter()
            .take_while(|&&j| nodes[j].at.x - nodes[i].at.x <= widest)
        {
            if near(i, j)? {
                let (a, b) = (root(&mut parents, i), root(&mut parents, j));
                parents[a.max(b)] = a.min(b);
            }
        }
    }

    let mut chains: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..nodes.len() {
        chains.entry(root(&mut parents, i)).or_default().push(i);
    }
    for members in chains.values() {
        for (k, &i) in members.iter().enumerate() {
            for &j in &members[k + 1..] {
                if !near(i, j)? {
                    return Err(NewVertexError::Fault(BooleanFault::AmbiguousVertices {
                        vertices: named(nodes, members),
                    }));
                }
            }
        }
    }
    Ok(chains.into_values().collect())
}

/// The vertices of the operands among the members, or the edges and faces if
/// there is none.
fn named(nodes: &[Node], members: &[usize]) -> Vec<EntityRef> {
    let of = |old: bool| -> BTreeSet<EntityRef> {
        members
            .iter()
            .filter(|&&i| nodes[i].old.is_some() || !old)
            .flat_map(|&i| nodes[i].of.into_iter().flatten())
            .collect()
    };
    let vertices = of(true);
    let found = if vertices.is_empty() {
        of(false)
    } else {
        vertices
    };
    found.into_iter().collect()
}

fn position(nodes: &[Node], members: &[usize]) -> Point3 {
    let rank = |i: &&usize| nodes[**i].old.unwrap_or(2);
    let best = members.iter().min_by(|a, b| {
        rank(a)
            .cmp(&rank(b))
            .then(in_order(nodes[**a].at, nodes[**b].at))
    });
    nodes[*best.unwrap_or(&members[0])].at
}

/// The stored tolerance of the vertex: the largest of its old vertices', or
/// just over the distance to a point that is not within what ends there.
fn covering(
    nodes: &[Node],
    members: &[usize],
    at: Point3,
    session: Tolerance,
) -> Result<Option<f64>, NewVertexError> {
    let mut needed: Option<f64> = None;
    for node in members.iter().map(|&i| &nodes[i]) {
        if node.old.is_some() {
            needed = largest(needed, node.stored);
        }
        let own = (node.at, node.stored);
        for &(point, stored) in std::iter::once(&own).chain(&node.reach) {
            if !coincide(at, point, widened(session, stored)?)? {
                let mut value = just_over(at, point, session)?;
                let limit = session.max_entity_linear();
                // The rounded length can pass the limit where the point does not.
                if value > limit && coincide(at, point, widened(session, Some(limit))?)? {
                    value = limit;
                }
                needed = largest(needed, Some(value));
            }
        }
    }
    if needed.is_some_and(|needed| needed > session.max_entity_linear()) {
        return Err(NewVertexError::Fault(BooleanFault::ToleranceExceeded {
            from: named(nodes, members),
        }));
    }
    Ok(needed)
}

fn largest(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.max(b)),
        (a, b) => a.or(b),
    }
}

/// The least `f64`, or nearly, that `a` and `b` are strictly closer than.
fn just_over(a: Point3, b: Point3, session: Tolerance) -> Result<f64, NewVertexError> {
    let mut value = (a - b).length().next_up();
    loop {
        let at = Tolerance::new(value, session.angular()).map_err(|_| overflow())?;
        if coincide(a, b, at)? {
            return Ok(value);
        }
        value = value.next_up();
    }
}

/// That no vertex with something of the first operand is within the guard band
/// of another with something of the second.
fn check_guard_band(
    nodes: &[Node],
    groups: &[Group],
    tolerance: Tolerance,
) -> Result<(), NewVertexError> {
    let limit = tolerance.guard_band();
    // An infinite band cannot be a tolerance: every pair is then inside it.
    let band = Tolerance::new(limit, tolerance.angular()).ok();
    let names: Vec<[Option<EntityRef>; 2]> = groups
        .iter()
        .map(|group| {
            [0, 1].map(|side| {
                let of = group.members.iter().filter_map(|&i| nodes[i].of[side]);
                of.min()
            })
        })
        .collect();
    for (i, a) in groups.iter().enumerate() {
        for (j, b) in groups
            .iter()
            .enumerate()
            .skip(i + 1)
            .take_while(|(_, b)| b.at.x - a.at.x <= limit)
        {
            let pair = match (names[i], names[j]) {
                ([Some(first), _], [_, Some(second)]) => (first, second),
                ([_, Some(second)], [Some(first), _]) => (first, second),
                _ => continue,
            };
            let apart = band
                .is_some_and(|band| within_or_at(array(a.at), array(b.at), band) == Some(false));
            if !apart {
                return Err(NewVertexError::Fault(BooleanFault::GuardBandViolation {
                    first: pair.0,
                    second: pair.1,
                    distance: (a.at - b.at).length(),
                    limit,
                }));
            }
        }
    }
    Ok(())
}
