## PR #188 — 2026-12-13

Task G7 part 2, `Surface` for `Torus`. The torus stores no tolerance: part 1's refusal keeps `normal` defined on every accepted domain. Rejected: storing `linear` as `Cone` does (G5, PR #167), a field no answer depends on that makes otherwise equal tori unequal.
Revisit: if a torus ever accepts a domain touching its axis; store `linear` in crates/geometry/src/torus.rs, which adds a field and changes `PartialEq`. Cheap while tori are stored only in tests.

`v = 0` is the outermost circle and `v` turns toward `+z`. Rejected: `v` measured from the top. ISO 10303-42's convention was not read; owner question.
Revisit: if the standard or G10 needs the other origin; it changes every stored torus domain and p-curve, so it is expensive once G4 and G10 have landed.

A `u` arc is measured at the largest distance from the axis over the `v` domain and a `v` arc at `r` times its length. Rejected: `R` times the `u` length, which refuses a narrow `u` strip on a fat outer patch with a small `R`. Cheap to change (two lines in `Torus::new`).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/188; crates/geometry/src/torus.rs:43 (`Torus` has no tolerance field); crates/geometry/src/torus.rs:104-105 (the `v` arc at `minor_radius` times its length and the `u` arc at `farthest` times its length, in `Torus::new`); crates/geometry/src/torus.rs:241 (`normal`); https://github.com/oakprow-labs/rcad-kernel/pull/167 and crates/geometry/src/cone.rs:44 (`Cone` stores `linear`, the rejected option); docs/plan.md:934 (parameters follow ISO 10303-42, whose `v` origin was not read). The rejected `v` from the top and `R` times the `u` length are the author's own, no source.
