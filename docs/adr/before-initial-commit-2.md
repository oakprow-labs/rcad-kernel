## Before the initial commit (2) — 2026-09-14

`Tolerance::is_parallel` treats antiparallel directions (angle within
angular tolerance of π, not just of 0) as parallel. Rejected: only
angle-near-zero counting as parallel. For most CAD purposes a line and its
reversed direction are the same line, so a reversed edge/tangent shouldn't
read as "not parallel" to call sites built on `is_parallel`. Parasolid's
angular precision is the source of the `1e-11` tolerance value; the
antiparallel decision itself is ours, not something their docs state.

`Tolerance::new` returns a `ToleranceError` local to the `numeric` crate,
not a shared kernel-wide error type. Rejected: defining a shared error type
now. This is the first fallible API in the codebase, so there's no second
data point yet for what a shared "typed kernel error" needs to represent —
guessing its shape from one caller risks designing it around the wrong
case. Revisit once `geometry` or `topology` need their own fallible
constructors and a real common shape is visible.

Edit (2026-12-12): Like the first PR #11 entry, this came with the initial commit
and is not about this repository's PR #18.

Edit (2026-12-14): Retitled from "PR #18" to mark it as a decision from before the initial commit; the text above is unchanged.

