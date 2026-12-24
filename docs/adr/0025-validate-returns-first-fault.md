## PR #25 — 2026-12-12

`validate()` returns the first fault. Rejected: a list of all of them, where one
broken link shows up as many faults.

A fault names its entity by kind and handle. Rejected: a stable ID, which does
not say what kind of entity it belongs to.

Winding is checked between the two sides of each edge. Rejected for now:
checking it against the outside of the solid, which a face does not record.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/25; first fault stopped at, `validate`, crates/topology/src/validate.rs:136-168 (the list-of-all rejection is the author's own, no source); fault by kind and handle, `Entity`, crates/topology/src/validate.rs:25, with the stable-ID distinction between traversal and persistence, docs/design.md:186-197 (the rejected stable-ID option is the author's own, no source); winding between twins, `check_winding`, crates/topology/src/validate.rs:680 and `InconsistentWinding`, validate.rs:364, with the loop rule at docs/design.md:320; the rejected outside-of-solid check rests on open question Q1, docs/drafts/phase-3.md:159 (no other source).

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/25; first fault stopped at, `validate`, crates/topology/src/validate.rs:136-168 (the list-of-all rejection is the author's own, no source); fault by kind and handle, `Entity`, crates/topology/src/validate.rs:25, with the stable-ID distinction between traversal and persistence, docs/design.md:186-197 (the rejected stable-ID option is the author's own, no source); winding between twins, `check_winding`, crates/topology/src/validate.rs:680 and `InconsistentWinding`, crates/topology/src/validate.rs:62 (raised at :364), with the loop rule at docs/design.md:320; the rejected outside-of-solid check rests on open question Q1, docs/drafts/phase-3.md:159 (no other source).
