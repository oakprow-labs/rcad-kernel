# 456. A boolean's result is returned only after validate_geometry, and an inside-out shell is VoidResult

Status: accepted, 2026-12-27.

## Context

P5-30 checks a boolean's result before returning it: `validate`, the geometric check, and the sign of each shell's volume. `validate_geometry` already runs all three, and calls a negative shell a fault. In a boolean's result such a shell is the wall of a cavity. The volume of a shell means nothing for a body that fails the other checks. `BooleanFault` has no variant for a result that fails them.

## Decision

- `checked` runs `validate_geometry` once, at the options' tolerance. Its order is `validate`, then the comparison of shapes, then the signed volume of each shell of a solid. This departs from the plan, which asks for the volumes first.
- `ShellInsideOut` becomes `BooleanFault::VoidResult`. `ShellUndecided` becomes `Failure::Undecided`. Every other error becomes `Failure::Invalid`. An empty body passes.
- Shells are judged in storage order and the first that does not pass is told.
- `run` chains `check_operands`, the steps of P5-21 to P5-29 and `checked`.
- A step's error that holds a `BooleanFault` is that fault, in a `BooleanError`. Any other is `RunError::Failed`, crate-private, with both operands.
- No result is returned with an error, and no result is returned unchecked.
- The tests ask for a second opinion with rays from outside: along a ray that is not in doubt, the crossings go in and out in turn, and in first.

## Rejected

- Asking each shell's signed volume before `validate`, which is the order in docs/plan.md (P5-30). An open solid has no volume and would be told as undecided, and a damaged body with a negative volume would be told as a cavity. The reasons are the author's own.
- Asking the signed volumes after `validate` and before the comparison of shapes. A body with p-curves off their edges would be judged by a volume that means nothing, and every volume would be worked out twice. The author's own.
- A ray from outside as the check itself. PR 397 rejects it: it can hit an edge.
- New variants of `BooleanFault` for an unsound or undecided result. Public names are the owner's to choose, and nothing public calls a boolean yet. The author's own.
- Panicking on a result that does not pass. The kernel is used over FFI (CLAUDE.md).
- Judging every shell and telling a cavity before an undecided shell. Each volume would be worked out twice on that path. The author's own.

## Consequences

- P5-32 can call `run`. A public boolean needs a name for `Failure`.
- A fault of an earlier step that turns a whole lump inside out is also called `VoidResult`; it is still an error.
- Limits: docs/enhancements.md, "The check before a boolean returns: what it does not tell".

Revisit: when a boolean is made public; give `Failure` a public variant. Adding one to a `#[non_exhaustive]` enum is cheap, renaming it later is not.

Revisit: V1 and P5-48, when solids may have cavities; `refusal` in `crates/kernel/src/boolean/run.rs` must then tell the wall of a cavity from a lump that is inside out. Cheap.

## Sources

- docs/plan.md, P5-30 and S9.
- [PR 397](0397-a-solid-is-the-right-way-out.md): `validate_geometry` and `signed_shell_volume`. [PR 312](0312-boolean-errors-hand-back-operands.md): the error types. [PR 452](0452-both-operands-are-cut-open-along-the-arcs-and-the-kept.md): a cavity is left to this check.
- crates/topology/src/geometric.rs (`validate_geometry`, `check_way_out`), crates/kernel/src/boolean/run.rs.
- Tests: crates/kernel/src/assemble/tests/checked.rs and checked/unevaluable.rs.
- No other kernel was consulted.

Edit (2026-12-27): PR #PRNUM makes the boolean public. `Failure` stays private. `kernel::boolean` tells each as a `BooleanFault`: an unsupported pair as `UnsupportedPair`, numbers of unrelated ID sources that clash as `InvalidOperand` with `UnrelatedIdSources`, and every other as `Unsolved`. The step's error is the `source` of the `BooleanError`, for logs.
