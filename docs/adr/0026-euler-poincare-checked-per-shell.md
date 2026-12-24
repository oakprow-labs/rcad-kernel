## PR #26 — 2026-12-12

The Euler-Poincaré formula is checked for each shell, with any whole number of
handles. Rejected: storing the number, which nothing needs yet and every
operator would have to maintain; and one count for the body, where errors in
two shells can cancel.

Fans and connectedness are checked too. Rejected: relying on the formula, which
two pinched vertices or a stray torus satisfy.

Edit (2026-12-12): validate() rejects two shells that share one vertex as a
non-manifold vertex, since the design is manifold-only; rejected accepting
them, which needs radial-edge. It accepts a face with a lone-vertex inner loop
(a point-sized hole), an ordinary intermediate state of the Euler operators.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/26; crates/topology/src/validate.rs:389 `check_euler_poincare`; validate.rs:462 `check_fans`; validate.rs:487 `check_shells_connected`; validate.rs:70 `Fault::NonManifoldVertex`; validate.rs:303-308 (lone-vertex loops); docs/design.md:264-267 (manifold-only halfedge design, radial-edge as the migration path); docs/design.md:1070-1071 (Mäntylä, *An Introduction to Solid Modeling* (1988), for the Euler-Poincaré formula). The rejected options are the author's own, with no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/26; crates/topology/src/validate.rs:389 `check_euler_poincare`; crates/topology/src/validate.rs:462 `check_fans`; crates/topology/src/validate.rs:487 `check_shells_connected`; crates/topology/src/validate.rs:70 `Fault::NonManifoldVertex`; crates/topology/src/validate.rs:303-308 (lone-vertex loops); docs/design.md:264-267 (manifold-only halfedge design, radial-edge as the migration path); docs/design.md:1070-1071 (Mäntylä, *An Introduction to Solid Modeling* (1988), for the Euler-Poincaré formula). The rejected options are the author's own, with no source.
