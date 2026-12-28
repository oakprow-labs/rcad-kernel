//! The search for two segments, one of each polyline, that meet.

use super::LocateError;
use geometry::Point2;

pub(super) type Segment = (Point2, Point2);

/// The answer of `meet` at the first pair, by `ones` and then `others`, that is
/// not `Ok(false)`. `meet` must be `Ok(false)` for two segments whose boxes are
/// apart. `looked` counts the pairs compared.
pub(super) fn any_meet(
    ones: &[Segment],
    others: &[Segment],
    looked: &mut usize,
    mut meet: impl FnMut(Segment, Segment) -> Result<bool, LocateError>,
) -> Result<bool, LocateError> {
    for &one in ones {
        for &other in others {
            *looked += 1;
            if meet(one, other)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests;
