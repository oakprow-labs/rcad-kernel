# 391. Keep each operation on one thread until the booleans are in

Status: accepted, 2026-12-24.

## Context

The kernel starts no thread, and no document said so or said what a caller with many cores can do. Reviews also left two gaps in the tests: the limits at which an extruded spline side is refused as flat, and the second span that a fit tries when a row is on a knot.

## Decision

- **Each operation stays on one thread for now.** Spreading one operation over several cores comes after the booleans of phase 5. docs/enhancements.md has the options, with `std::thread::scope` recommended.
- **Whatever is built then gives the same result bit by bit for every number of threads**, IDs and the error returned included.
- **Separate operations on a caller's own threads are supported, and tested.** Bodies, profiles, options, results and errors are `Send` and `Sync`. `PathFrames` and `BoundarySide` are not, because they borrow a `&dyn Curve` or `&dyn Surface`.
- **The flat-side rule of an extrusion is tested on bodies, at each of its three comparisons**, with scenes in which every number at the limit is exact: a width or a reach `<` the linear tolerance is refused, and a spline bent by `<` the linear tolerance is straight.
- **The second span of a knot is tested through a curve fit.** Curve and surface fits place knots with the same function, and five rows on a line are enough.

## Rejected

All are the author's own, apart from the scene with a flat rectangle and the grids, which reviewers named.

- `rayon` now. It is allowed (MIT or Apache-2.0), but it brings five more crates, and its default pool is shared by the whole process, against design.md's rule on global state.
- Threads now, before there is a boolean to measure. Nothing shows yet which part is slow.
- `Send + Sync` as a requirement of the `Curve` and `Surface` traits, which would make the two borrowing types cross threads. It would refuse callers' own types that cannot cross, and break them.
- The scene with a rectangle in the plane z = 0 pushed 1 m along its side and 0.0025 mm up. Rounding decides exactly at that limit, so it cannot tell `<` from `<=`. The test tilts the rectangle and pushes along z instead.
- Random grids with two lines 1e-6 apart for the second span. The outcome depends on the seed, and a failure would not say what went wrong.

## Consequences

- A public type that stops being `Send` or `Sync` fails to compile in the tests of `kernel` or `intersect`, if it is one listed there or part of one.
- One large operation is no faster on a machine with many cores.

Revisit: once the booleans of phase 5 are in and measured; add a number of threads to the options of the slow operations, with 1 as the default. Cheap, since the option structs can grow.

## Sources

Lines as of [3570911](https://github.com/oakprow-labs/rcad-kernel/tree/3570911), the commit this branch started from.

- docs/design.md:588 (no global mutable state).
- Code: crates/construct/src/extrude.rs:167-179 (the three comparisons), crates/fit/src/approximation.rs:410 (`place_for`), crates/construct/src/path_frames.rs:84 (`PathFrames`), crates/geometry/src/boundary.rs:31 (`BoundarySide`).
- Existing tests: crates/fit/src/approximation.rs:492 (the unit test of `place_for`), crates/topology/tests/stable_ids.rs:96 (one ID source shared by threads).
- Earlier decisions: [PR 153](0153-circle-pushed-near-its-axis-is-a-cylinder.md) (the flat rule) and [PR 384](0384-extrude-with-one-function-for-solids-and-one-for-sheets.md) (extruded bodies).
- [rayon 1.12.0](https://crates.io/crates/rayon/1.12.0): licence and dependencies, read 2026-12-24. [ThreadPoolBuilder](https://docs.rs/rayon/1.12.0/rayon/struct.ThreadPoolBuilder.html): the global pool.
- No other kernel's code was read.
