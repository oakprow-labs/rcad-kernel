# 465. The boolean is one public function, and every private failure has a public fault

Status: proposed, 2026-12-27.

## Context

The steps of a boolean ran inside the crate only. `run` gave some failures as a `BooleanFault` and the rest as a private `Failure`. ADRs 0410, 0432 and 0456 ask for a public name for these before a boolean is public.

## Decision

- `boolean(first, second, operation, options)` returns `Result<BooleanResult, BooleanError>`. The operands are taken by value, and `first` minus `second` is the subtraction.
- `BooleanResult::report` is public. `BooleanRole` has `IntersectionEdge {}` and `IntersectionVertex {}`, both `#[non_exhaustive]`.
- `BooleanFault` gains `UnsupportedPair { first, second }` and `Unsolved { at }`. `InvalidOperandCause` gains `UnrelatedIdSources {}`.
- A pair of surfaces, or an edge and a face, that the step intersecting them is not solved for is `UnsupportedPair`. Clashing numbers of unrelated ID sources are `UnrelatedIdSources`, wherever a step meets them. Every other failure is `Unsolved`, naming only entities of the operands. That includes a step that cannot place a point because of an unsupported curve.
- The mapping names every variant of the crate's own errors, so a new one does not compile until it has a fault.
- `BooleanError::source()` gives the step's error. Its type and text are not API.
- `Copy` is taken off `BooleanOptions`. `RunError`, `Why` and `Failure` stay private.
- The rustdoc promises no more than the code was checked to do. It leaves out that stored tolerances stay under the growth limit.

## Rejected

- Three functions, `unite`, `subtract` and `intersect`: three names to keep, and `Operation` would have little use. The author's own.
- `boolean_solid`: the function may later take and return sheets (P5-49, P5-50). The author's own.
- Borrowed operands: docs/design.md has the operation consume them.
- `into_parts`: P5-43 adds merges to the result, and a pair has no room for them. ADR 0312 had left it until the report came.
- `is_empty`: `body().shells().is_empty()` says it. The author's own.
- A public `Failure` enum, or text in `Unsolved`: the first makes private steps permanent, the second invites parsing. ADR 0456 had suggested a public variant for `Failure`.
- One variant for both unsupported and unsolved: it would drop the two names that are known. The author's own.
- Refusing all unrelated ID sources in `check_operands`: it would refuse calls that work today. The author's own.
- Unit variants in `BooleanRole`: a field could not be added later (ADR 0454 expects a number).

## Consequences

- A caller that passed one `BooleanOptions` twice now clones it.
- `Unsolved` does not tell a near miss from a fault of the kernel.
- A body with an edge on a curve type of the caller's own can be refused as `UnsupportedPair` or as `Unsolved` with no names, depending on which operand it is.
- Limits: docs/enhancements.md, "The public boolean: what its errors do not tell".

Revisit: P5-37 to P5-43, when touching and near faces are taken; the errors become results, with no signature change. Cheap.

Revisit: if a caller needs to tell near misses apart; add a fault for each in `crates/kernel/src/boolean.rs`. Adding a variant is cheap, renaming or removing one is breaking.

Revisit: if callers write their own curve types; tell an unsupported curve as `UnsupportedPair` from every step that locates a point. Cheap, with no new name.

Revisit: P5-43, for a call that hands over body, report and merges together. Cheap to add.

## Sources

- docs/design.md, "Boolean operations".
- ADRs 0312, 0410, 0432, 0454 and 0456.
- crates/kernel/src/boolean.rs, boolean/run.rs and new_vertices.rs.
- Tests: crates/kernel/tests/boolean.rs, boolean_refusals.rs and crates/kernel/src/boolean/mapping_tests.rs.
- No other kernel's code was read.