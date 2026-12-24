## PR #187 — 2026-12-13

Task G7 part 1, `Torus::new`. A torus is refused by one rule on the smallest distance from the axis over the `v` domain used, `R + r cos v <= linear`, as `GeometryError::TorusReachesAxis { distance }`, signed so G10 can tell touching from crossing. Rejected: refusing every `r >= R` (refuses pins and rounded shaft ends, which stay on the outer part); a rule on the radii plus an "outer part" flag (two checks, and "outer" is undefined for a shifted domain); a spline there (loses an exact surface); `ExtentBelowTolerance` (wrong cause); reusing `PastApex` (each shape names its own refusal, PR #166).
Revisit: if P4-27 needs a spindle or horn torus; add a separate shape or a spline (docs/enhancements.md, "A torus touching its axis") rather than loosen this rule in crates/geometry/src/torus.rs. Loosening it is cheap in code but makes `normal` fallible.

The axis rule is `<=`: a distance exactly at the tolerance is refused, since the normal rule of task 21 (PR #64) reduces to `rho <= linear` for a torus. Rejected: the extent rule's `<`, which accepts a circle with no normal. `R` below the linear tolerance is `ExtentBelowTolerance` and exactly at it is accepted. Rejected: accepting `R = 0` as a second spelling of the sphere (G6). design.md's "strictly less" is read as refined by the plan's tolerance, not contradicted.
Revisit: if the owner wants `R = linear` refused too; one comparison in `Torus::new`, cheap now, costly once tori are stored.

`Torus::axis_distance(v)` is public, with its rounding order stated, so tests, G10 and P4-27 name the quantity the rule uses. Rejected: private, where each caller re-derives it. The name is provisional (owner question).
Revisit: if the owner prefers another name or private; a rename in torus.rs and its tests, cheap before release.


Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/187; crates/geometry/src/torus.rs:80 `Torus::new` and :102 `TorusReachesAxis`; crates/geometry/src/torus.rs:137 `axis_distance`; crates/geometry/src/error.rs:59 `TorusReachesAxis`, :61 `ExtentBelowTolerance`, :52 `PastApex`; docs/design.md:396-404 (tube radius strictly less; rejected refusing every r >= R, and a spline); docs/enhancements.md:760 (a torus touching its axis); docs/decisions/PR-166.md (each shape names its own refusal); docs/decisions/PR-64.md (normal rule of task 21). The rejected radii-plus-outer-part flag, the extent rule's `<`, accepting `R = 0` and a private `axis_distance` are the author's own, no source.
