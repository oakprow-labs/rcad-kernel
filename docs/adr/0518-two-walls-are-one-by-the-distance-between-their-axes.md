# 518. Two walls are one by the distance between their axes

Status: accepted, 2027-01-01.

## Context

`overlapping` says whether two faces at a contact are on one another. For two cylinders it looks at 32 places round each rim and where the rims cross. An offset that points between two of those places is seen up to half a percent too small. It also compares only the part that both walls have, so two short arcs can pass though their cylinders are farther apart. That is enough to refuse a pair, and too loose to answer one. P5-39 will answer walls that are one, so it needs a sharp limit.

## Decision

- Two walls are one if the difference of their radii plus the distance between their axes is strictly less than the call's tolerance.
- The distance is measured at the two ends of the heights that both walls have, along the first wall's axis, and the larger one counts. Between the ends it is never larger.
- The heights of a wall are those of the edges around it: lines by their ends, circles and ellipses in closed form, a spline by the span of its control points, which contains it. With an edge on any other kind of curve they are not known, and the wall is not one with another.
- Walls that share no height are not one. Any shared height above zero counts.
- The distance is taken over the whole turn, also for a wall that goes round a part of it.
- Stored tolerances do not widen the limit.
- `overlapping` keeps its comparison, which only refuses. The rule is built for tests only until a step answers walls that are one. Walls that are near and not one stay `EdgeOnFace`.

## Rejected

- The rule in place of the comparison in `overlapping`: walls that are near only over the angles that both have are then not listed, and some booleans of them go from `EdgeOnFace` to `Unsolved`. Two such pairs are tests in `crates/kernel/tests/boolean_refusals.rs` (the author's own).
- The rule beside the comparison, with a pair listed if either says so: in a sweep of 118,464 calls 474 changed, all with an offset one or two rounding steps under the tolerance, most from `Unsolved` to `EdgeOnFace` (the author's own).
- Places round the rims as the rule: the error depends on the direction of the offset (the author's own).
- Only the angles that both walls have: it accepts more short arcs, and needs the largest gap over a range of angles at each end (the author's own).
- The whole patch of each wall: a long wall that leans would be refused for a part that the other does not reach (the author's own).
- Samples for the height of a slanted or wavy edge: they understate the shared part, and so the distance (the author's own).

## Consequences

- No answer of a boolean changes.
- The step that answers walls asks `walls_are_one` before it lets a listed pair through, and takes the `#[cfg(test)]` off the module.
- At the tolerance but for rounding, the order of the two walls can decide, and the comparison and the rule can differ.
- Short arcs whose centres are badly known can be near one another all over and still not be one (docs/enhancements.md).
- Revisit: if imported parts are refused for that reason; compare only the shared angles, in `crates/kernel/src/edge_contacts/walls.rs`. Cheap, as all of it is private.

## Sources

- docs/plan.md, P5-39.
- ADR 0502, ADR 0503, ADR 0511.
- `crates/kernel/src/edge_contacts/walls.rs`, `crates/kernel/src/edge_contacts.rs` (`overlapping`, `lifted`), `crates/kernel/tests/boolean_refusals.rs`.

Edit (2027-01-01): PR #PRNUM. The module of the rule is no longer built for tests only: marking seams and drawing rims on walls ask it. A boolean cannot reach either yet, and `overlapping` keeps its comparison.
