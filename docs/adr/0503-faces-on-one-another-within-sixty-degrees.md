# 503. Faces on one another leave a contact within sixty degrees

Status: accepted, 2026-12-30.

## Context

`overlapping` asked that two faces leave a contact the same way by the sign of one dot product (ADR 0502). At a right angle that is zero but for rounding. In a turned placement the only places then compared can lie on the line that the two faces share, so bodies that only touch were labelled `On` and refused as `EdgeOnFace`.

## Decision

The dot product of the two unit directions must be over 0.5. At 0.5 and under, the faces are not on one another.

## Rejected

- Comparing a place inside the shared part and keeping the sign test: it needs a way to choose such a place (the second option in docs/enhancements.md, from the review of P5-38, part 1).
- A limit at the angular tolerance: faces within the linear tolerance of one another over a narrow strip differ by far more than it (the author's own).
- A limit just over zero, as a bound on rounding: it would have to follow the size and place of the bodies (the author's own).

## Consequences

- Calls that were refused as `EdgeOnFace` for this reason now answer.
- Planes at 60 to 90 degrees are within the tolerance of one another only within 1.2 tolerances of the line in which they cross. Such a strip is no longer taken to be on the other face. No body that reaches this is known (docs/enhancements.md).
- Revisit: if a real overlap narrower than that is found; the limit is `NEAR` in `edge_contacts.rs`, and changing it is cheap.

## Sources

- `crates/kernel/src/edge_contacts.rs` (`overlapping`, `NEAR`)
- docs/adr/0502-label-the-sides-of-a-contact.md
