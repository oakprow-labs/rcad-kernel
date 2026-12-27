//! What a boolean checks before it starts: that both operands are solids and
//! fit to work on, and that the two are not too large or too finely detailed
//! for the tolerance.

use crate::{
    BooleanError, BooleanFault, BooleanOptions, EntityRef, InvalidOperandCause, Kind, Operand,
};
use numeric::{Tolerance, coincident, within_or_at};
use std::collections::BTreeSet;
use topology::{Body, BodyKind, Entities, StableId};

/// Checks that two bodies can be the operands of a boolean, and gives them back.
///
/// The checks run in this order, on the first operand and then the second,
/// and the first one that fails is the error:
///
/// 1. Both are solids, else [`BooleanFault::SheetOperand`].
/// 2. No vertex or edge has a stored tolerance over the growth limit, which is
///    [`Tolerance::max_entity_linear`] of the options' tolerance (exactly at
///    it passes), else [`InvalidOperandCause::ToleranceOverLimit`].
/// 3. Each passes [`Body::validate_geometry`] at the options' tolerance, else
///    [`InvalidOperandCause::Invalid`]. A solid that is inside out does not,
///    and until voids are modelled nor does one with a cavity.
/// 4. They share no ID of a vertex, an edge or a face, else
///    [`InvalidOperandCause::SharedId`], naming the lowest, vertices first.
/// 5. The two together are at most [`Tolerance::max_extent`] across (exactly
///    at it passes), else [`BooleanFault::ModelTooLarge`]. The extent is the
///    longest side of the box around every vertex of both.
/// 6. Within each operand, two vertices that do not coincide are more than
///    [`Tolerance::guard_band`] apart (exactly at it is refused), else
///    [`BooleanFault::GuardBandViolation`], naming the two vertices, the lower
///    ID first. Vertices coincide as `validate` has it: strictly closer than
///    the larger of their tolerances, each widened by its stored value.
///
/// Both tolerances are measured from the options' tolerance, not from the
/// largest stored in an operand.
///
/// Nothing changes a body, and a refusal hands both back inside the error.
pub fn check_operands(
    first: Body,
    second: Body,
    options: BooleanOptions,
) -> Result<(Body, Body), BooleanError> {
    match find_fault(&first, &second, options.tolerance()) {
        Ok(()) => Ok((first, second)),
        Err(fault) => Err(BooleanError::new(fault, first, second)),
    }
}

fn find_fault(first: &Body, second: &Body, tolerance: Tolerance) -> Result<(), BooleanFault> {
    let operands = [(Operand::First, first), (Operand::Second, second)];
    for (operand, body) in operands {
        if body.kind() != BodyKind::Solid {
            return Err(BooleanFault::SheetOperand { operand });
        }
    }
    for (operand, body) in operands {
        check_growth(operand, body, tolerance)?;
    }
    for (operand, body) in operands {
        if let Err(error) = body.validate_geometry(tolerance) {
            return Err(BooleanFault::InvalidOperand {
                cause: InvalidOperandCause::Invalid { operand, error },
            });
        }
    }
    check_shared_ids(first, second)?;
    check_size(first, second, tolerance)?;
    for (_, body) in operands {
        check_guard_band(body, tolerance)?;
    }
    Ok(())
}

/// The live entities with their IDs. A handle from `iter` always has one.
fn with_ids<T>(entities: &Entities<T>) -> impl Iterator<Item = (StableId, &T)> {
    entities
        .iter()
        .filter_map(|(handle, entity)| Some((entities.id(handle).ok()?, entity)))
}

fn check_growth(operand: Operand, body: &Body, tolerance: Tolerance) -> Result<(), BooleanFault> {
    let limit = tolerance.max_entity_linear();
    let over = |entity, stored: f64| BooleanFault::InvalidOperand {
        cause: InvalidOperandCause::ToleranceOverLimit {
            operand,
            entity,
            stored,
            limit,
        },
    };
    for (id, vertex) in with_ids(body.vertices()) {
        match vertex.tolerance() {
            Some(stored) if stored > limit => return Err(over(EntityRef::vertex(id), stored)),
            _ => {}
        }
    }
    for (id, edge) in with_ids(body.edges()) {
        match edge.tolerance() {
            Some(stored) if stored > limit => return Err(over(EntityRef::edge(id), stored)),
            _ => {}
        }
    }
    Ok(())
}

fn check_shared_ids(first: &Body, second: &Body) -> Result<(), BooleanFault> {
    fn shared<T>(kind: Kind, first: &Entities<T>, second: &Entities<T>) -> Option<EntityRef> {
        let ours: BTreeSet<_> = with_ids(first).map(|(id, _)| id).collect();
        with_ids(second)
            .map(|(id, _)| id)
            .filter(|id| ours.contains(id))
            .min()
            .map(|id| EntityRef { kind, id })
    }
    let found = shared(Kind::Vertex, first.vertices(), second.vertices())
        .or_else(|| shared(Kind::Edge, first.edges(), second.edges()))
        .or_else(|| shared(Kind::Face, first.faces(), second.faces()));
    match found {
        Some(entity) => Err(BooleanFault::InvalidOperand {
            cause: InvalidOperandCause::SharedId { entity },
        }),
        None => Ok(()),
    }
}

fn check_size(first: &Body, second: &Body, tolerance: Tolerance) -> Result<(), BooleanFault> {
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for body in [first, second] {
        for (_, vertex) in body.vertices().iter() {
            let p = vertex.position();
            for (axis, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                low[axis] = low[axis].min(c);
                high[axis] = high[axis].max(c);
            }
        }
    }
    let extent = (0..3)
        .map(|axis| high[axis] - low[axis])
        .fold(0.0, f64::max);
    if extent <= tolerance.max_extent() {
        Ok(())
    } else {
        Err(BooleanFault::ModelTooLarge {
            ratio: extent / tolerance.linear(),
            limit: Tolerance::DYNAMIC_RANGE,
        })
    }
}

/// A vertex, as the guard band sees it.
struct Site {
    id: StableId,
    at: [f64; 3],
    tolerance: Tolerance,
}

fn check_guard_band(body: &Body, tolerance: Tolerance) -> Result<(), BooleanFault> {
    let mut sites: Vec<Site> = with_ids(body.vertices())
        .map(|(id, vertex)| {
            let p = vertex.position();
            let widened = vertex
                .tolerance()
                .and_then(|stored| tolerance.with_linear_at_least(stored).ok());
            Site {
                id,
                at: [p.x, p.y, p.z],
                tolerance: widened.unwrap_or(tolerance),
            }
        })
        .collect();
    sites.sort_by(|a, b| a.at[0].total_cmp(&b.at[0]).then(a.id.cmp(&b.id)));

    let band = tolerance.guard_band();
    // An infinite band cannot be a tolerance: every pair is then inside it.
    let band_tolerance = Tolerance::new(band, tolerance.angular()).ok();
    let inside = |a: [f64; 3], b: [f64; 3]| match &band_tolerance {
        Some(band) => within_or_at(a, b, *band) != Some(false),
        None => true,
    };
    for (i, a) in sites.iter().enumerate() {
        // Sorted by x, so a gap along x over the band ends the search. The gap
        // is rounded, but rounding is monotonic and the band is an `f64`: a true
        // gap within the band is never rounded over it.
        for b in sites[i + 1..]
            .iter()
            .take_while(|b| b.at[0] - a.at[0] <= band)
        {
            let wider = if a.tolerance.linear() >= b.tolerance.linear() {
                a.tolerance
            } else {
                b.tolerance
            };
            if coincident(a.at, b.at, wider) == Some(true) || !inside(a.at, b.at) {
                continue;
            }
            let (low, high) = if a.id < b.id { (a, b) } else { (b, a) };
            let gaps = [0, 1, 2].map(|k| a.at[k] - b.at[k]);
            return Err(BooleanFault::GuardBandViolation {
                first: EntityRef::vertex(low.id),
                second: EntityRef::vertex(high.id),
                distance: gaps.iter().map(|g| g * g).sum::<f64>().sqrt(),
                limit: band,
            });
        }
    }
    Ok(())
}
