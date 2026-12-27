# 471. Make the slowest tests' code faster only where results stay bit for bit

Status: accepted, 2026-12-27.

## Context

The nightly runs the whole suite ten times under one time limit, on runners whose speed varies. PR 466 took a fifth off. A further quarter was aimed at, with results unchanged bit for bit and no test reduced.

## Decision

Remove only work that is done more often than it is used:

- Up to two derivative vectors are held in place, not in a list on the heap.
- A measure makes each Gauss rule once per call, in a value that lives for that call.
- The point that comes with a surface's derivatives is used as its own point only for the plane, cylinder, cone, sphere and torus of `geometry`, told by type.
- A fit keeps the basis values of its solve for its residuals.
- The measuring oracle's second coarse pass takes the first pass's points and normals again, and it reads the clock once every 64 rules.

The result is about an eighth of the suite's CPU time, short of the aim.

## Rejected

- Using the derivatives' point for every surface. A surface defined elsewhere, or a spline, is not known to compute the two the same way. The author's own.
- A table of Gauss rules shared between calls. It needs global state, or constants that would not be the bits that each platform's maths library gives. The author's own.
- A cheaper norm than `hypot` in the least-squares rows, another root finder for the ellipse's nearest point, and more than one knot a pass. Each changes results. The author's own.
- Removing the second `validate_geometry` of a body in the assembly tests. It is a test's own assertion. The author's own.
- Restarting the fit from the first column that a new knot changes. Same results, but new state in `BandedLeastSquares` with its own proof: left for its own change (docs/enhancements.md).

## Consequences

- A surface type added to `geometry` is evaluated twice by the measures until it is added to the list.
- The oracle can run up to 63 rules past its time budget.
- Derivative values are larger to move than before, and cost no allocation at the orders measures use.

Revisit: the nightly nears its time limit again; start with the fit's restart, in `crates/fit/src/approximation.rs` and `solver.rs`.

## Sources

- docs/enhancements.md, "A fit is made again from the start for every knot" (PR #466).
- Profiles by CPU-time sampling of the test binaries at `opt-level` 1.