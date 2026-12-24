## PR #164 — 2026-12-13

Task P6-1, first half.
- One generic `Report<R>` with the role as a parameter. Rejected: a type for each operation, which the feature tree would have to know one by one; and a string or trait object for the role, which loses exhaustive matching.
- The key of an entry is the result entity, and `Kept` and `Moved` carry nothing. Rejected: carrying the operand's ID, which lets a mismatch be written down.
- Removed entities are listed, not inferred. Rejected: taking every unmentioned operand entity as removed, which makes a forgotten one look right.
- An operand entity named by a piece and a merge, or by two merges, is in pieces. Rejected: an error, which leaves overlapping faces (P5-38) with no valid report; and two fates, which design.md rules out.
- Sources and request indices are sets. Rejected: lists, whose order means nothing, which can hold duplicates, and which make two equal reports unequal. What order would tell goes in the role.
- A `Made` entry may have no sources. Rejected: requiring one, since a cap is named by its role alone.
- The checker takes `Inventory` lists, not bodies. Rejected: bodies, because an operation consumes its operands and the caller no longer has them.
- The checker returns the first fault in a fixed order. In a merge, each source is checked before the count. Rejected: collecting all faults, which tests and callers do not need; and counting first, which hides a bad source behind a short merge.
  Revisit: if a feature tree wants to show every fault of a report at once.
- IDs in the result are taken to be unique across kinds, as they are in a body. Rejected: another error for it, which only an inventory made by hand can reach. Operands are checked, because two bodies can share IDs.
  Revisit: if anything but a `Body` becomes the source of an inventory.
- `Inventory::of` skips an entity whose ID lookup fails. That cannot happen for a live entity of a body, and a test with removed entities and reused slots shows the inventory follows the live ones. Rejected: returning a `Result`, for a fault the public API cannot produce.
  Revisit: if `Entities` can ever hold a live entity without an ID; `Inventory::of` in `crates/kernel/src/check.rs` would return a `Result` (cheap now, a breaking change once callers exist).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/164; docs/design.md:213-218 (one fate per operand entity, which rules out two fates); the rejected per-operation type at docs/plan.md:789-790 (P6-1); docs/plan.md:2207 (P5-38, overlapping faces); crates/kernel/src/report.rs:48 (Entry), :61 (Made), :79 (Fate), :99 (Report), :149 (fates); crates/kernel/src/check.rs:24 (Inventory::of), :252-259 (fault order), :263 (check), :284 (SharedOperandId), :316-321 (sources checked before TooFewMerged). The other rejected options (string or trait object roles, carrying the operand ID, inferring removals, an error for overlap, lists, requiring sources, bodies, collecting all faults, counting first, another ID error, a Result from Inventory::of) are the author's own, no source.
