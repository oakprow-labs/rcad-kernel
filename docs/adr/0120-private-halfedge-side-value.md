## PR #120 — 2026-12-13

Task B1.
- A halfedge holds one value, `HalfEdgeSide { OnFace { parent_loop, pcurve }, Free }`, private to the crate. Rejected: two `Option` fields, which could disagree; no twin on a boundary edge, which breaks `twin()` for every caller; a loop with no face round the hole, which makes `Loop::face` optional and creates and destroys a loop ID whenever a boundary splits or joins. Also rejected: `Option<OnFace>`, where `None` does not say "free"; and a public enum, which would fix `Arc` in the API when callers need only the two accessors.
  Revisit: if a caller has to match on both accessors at once.
- This changes PR #8's rejection of an optional p-curve only in form: a halfedge on a face still cannot lack one.
- The name is `HalfEdgeSide`, from design.md's "side of an edge with no face on it". Rejected: `Side`, which `geometry` already uses for one-sided derivatives.
- A free halfedge is refused by name, with the new `TopologyError::FreeHalfEdge`, in this PR. Rejected: `StaleHandle`, which is untrue; `expect` or `unreachable!`, a panic that B2 would make reachable from a loaded record.
  Revisit: in B3, if boundary corners need a more specific name.
- `validate_structure()` refuses any free halfedge, with the existing `LoopNotClosed`. Rejected: a new `Fault` for one PR; letting free halfedges pass, which is a rule change in the PR that has none.
  Revisit: B2 replaces it.
- `record()` refuses a free halfedge. Rejected: optional record fields here, which are B2's change and its load errors.
  Revisit: B2 removes the refusal.
- `from_record` builds each halfedge `OnFace` with a stand-in loop, not `Free`, so a bad p-curve is still reported before an unknown ID.
- Prior art: Parasolid attaches SP-curves to fins (PR #8); nothing else was consulted.

Edit (2026-12-13): B2 keeps the one private `HalfEdgeSide` in memory. Only the record has two `Option`s, because the JSON of a halfedge on a face had to stay the same, and loading checks that they agree. `from_record` now builds a free halfedge `Free`, with no stand-in loop, and checks the side before it builds the p-curve. `record()` no longer refuses a free halfedge.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/120; docs/design.md:244-246 (free halfedge, "the side of an edge with no face on it"); crates/topology/src/entities.rs:35 (HalfEdgeSide), :87 (parent_loop), :101 (pcurve); crates/topology/src/error.rs:44 (FreeHalfEdge); crates/topology/src/validate.rs:209 (validate_structure), :318 and :338 (LoopNotClosed); crates/topology/src/record.rs:254 (record), :353 and :399 (from_record builds Free); crates/geometry/src/side.rs:9 (Side); docs/decisions/PR-8.md:9 (Parasolid attaches SP-curves to fins). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/120; docs/design.md:244-246 (free halfedge, "the side of an edge with no face on it"); crates/topology/src/entities.rs:35 (HalfEdgeSide), :87 (parent_loop), :101 (pcurve); crates/topology/src/error.rs:44 (FreeHalfEdge); crates/topology/src/validate.rs:209 (validate_structure), :318 and :338 (LoopNotClosed); crates/topology/src/record.rs:254 (record), :353 and :399 (from_record builds Free); crates/geometry/src/side.rs:9 (Side); docs/decisions/PR-8.md:9 (Parasolid attaches SP-curves to fins). The rejected two Option fields, no twin, a loop with no face, Option<OnFace>, a public enum, StaleHandle, expect or unreachable, a new Fault, letting free halfedges pass and optional record fields are the author's own, no source.
