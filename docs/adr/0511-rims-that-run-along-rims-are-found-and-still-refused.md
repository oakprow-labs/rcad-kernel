# 511. Rims that run along rims are found, and still refused

Status: proposed, 2026-12-31.

## Context

Stacked and overlapping cylinders meet where a circle edge of one body runs along a circle edge of the other. The search for contacts refused these before it could report them. Joining them needs the search to find them first, without changing what a boolean answers.

## Decision

- Two circles are apart by the difference of their radii, plus the distance of their centres, plus the larger radius times the sine of the angle between their planes. They are one if that is strictly under the tolerance.
- Two circle edges run together if their circles are one and either is a whole turn, or the middle between two neighbouring shared ends, going round, is on both.
- A circle lies in a wall's cylinder only if each stretch that it shares with the face is along a circle edge that is one circle with it.
- A circle along a circle is a contact only if the two whole circles are one at the call's tolerance, and the other edge has a piece with the same two ends round the middle.
- The contact is the one found from the first body's edge. The second body's edge must find the same piece of it.
- `touching_contacts` refuses each such contact as `EdgeOnFace`, crossing or not.

## Rejected

- Telling that two arcs run together by their shared ends: two halves of one circle share both ends and no stretch (the author's own).
- Taking a rim on a rim because the middle of the stretch is near the other edge: offset circles can be near at one point (the author's own).
- Judging the wall check by the distance at the middle of a stretch alone: by rounding, a radius off by exactly the tolerance passes at some seam angles (the author's own).
- Matching the two bodies' contacts by the distance between their middles: the start of the first edge's piece names the stretch without another threshold (the author's own).

## Consequences

- No answer of a boolean changes. Some refusals name another edge or face.
- A few refusals change kind, from `EdgeOnFace` to `GuardBandViolation`, `AmbiguousVertices` or, rarely, `TangentContact`, because the later steps are reached. They are near misses, and corners or seams within the guard band, also between bodies placed exactly on one another.
- At exactly the tolerance, rounding can make a pair `TangentContact` instead of `EdgeOnFace`: stacked drums off sideways, or a ring sector on a ring off along the axis.
- Revisit: rims on rims are joined; lift the refusal in `touching_contacts`. Cheap, as all of this is private.

## Sources

- docs/plan.md, task P5-39.
- ADR 0501, ADR 0507, ADR 0508.
- `crates/kernel/src/new_vertices.rs` (`circles_apart`, `arcs_run_together`, `check_lying`), `crates/kernel/src/new_vertices/lying.rs` (`shared_stretches`), `crates/kernel/src/edge_contacts.rs` (`stretches`, `piece_between`, `touching_contacts`).

Edit (2027-01-01): PR #PRNUM lifts the refusal of a rim on a rim whose walls leave it in opposite directions. The two tests that this file moved to `touching_contacts` now ask it of pairs whose walls overlap.
