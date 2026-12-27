# 462. The usage guide's sheet has one side, and saving does not refuse a flat solid

Status: accepted, 2026-12-27.

## Context

B7 asks for one-sided sheet fixtures and usage text, and says that saving refuses a solid whose faces all lie on one plane. PR #253 made the fixtures one-sided and put the refusal in STEP export. PR #328 removed STEP and reworded "export" to "saving" in the plan. Saving is now `Body::record()`.

## Decision

The first example of "Building a body" builds the two-sided square, removes the back face with `remove_face` and sets the kind to `Sheet`. `record()` does not refuse a flat solid. The clause is deleted from the plan and B7 is ticked, on the owner's approval of this PR.

## Rejected

- Refusing a flat solid in `record()` (the plan's wording). `record()` is also used on bodies still being built; an approximate trial made 107 tests fail, and an old two-sided file loaded as a solid could not be saved again. The author's own assessment.
- Refusing it in `validate()` too: a two-sided sheet stays legal in `topology`, and `validate_geometry` already refuses one marked as a solid. The author's own.
- Building the example's sheet without the two-sided step: the Euler operators reach a one-sided face through it. The author's own.

## Consequences

A solid with no volume saves and loads without an error. `validate_geometry` refuses it with `GeometricError::ShellUndecided` (S9), so a caller who wants to know can ask.

Revisit: a writer for a format that needs solids with volume, or the owner keeping the clause; the check would go in that writer, or in `record()` in `crates/topology/src/record.rs` with a new `TopologyError` variant.

## Sources

PR #253, PR #328, `docs/adr/0253-step-export-refuses-solid-without-volume.md`, `docs/adr/0328-remove-step-support.md`, the B7 entry of `docs/plan.md`.
