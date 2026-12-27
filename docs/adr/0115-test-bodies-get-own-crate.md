## PR #115 — 2026-12-13

Task S2, with PR #114.
- Test bodies have their own crate, `test-bodies`; the owner approved the name. Rejected: a feature of `topology`, which would be public and become a second modelling API; and copies in `examples/shared/`.
- A placement is a `Frame`. Rejected: a type of our own, which rigid transforms (G1) would replace.
- Each builder takes a tolerance. Rejected: always the default one, which makes exact tests at the limits impossible.
- Sizes go up to 1e6 mm. Rejected: no upper limit, since the closed-form facts stop being true of the rounded body.
- The hole is blind. Rejected: loading a body of genus 1 from a record, since these bodies are built with Euler operators only.
  Revisit: when P4-20 adds the genus operator.
- `topology` uses the crate in its tests, and the crate depends on `topology`. Cargo allows this cycle, as it does for `shape-checks`.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/115; crates/test-bodies/Cargo.toml:2 (crate name); crates/test-bodies/src/lib.rs:6 (Euler operators alone), :45 (MAX_MM = 1e6); crates/test-bodies/src/place.rs:32-37 (placement is a Frame; Place::new takes a tolerance), :19 (check_size); crates/test-bodies/src/blind_hole.rs:23-29 (a through hole has genus 1 and cannot be built; block_with_blind_hole); docs/plan.md:1651 (P4-20, the genus operator); crates/topology/Cargo.toml:24 and crates/test-bodies/Cargo.toml:13 (the cycle between topology and test-bodies); crates/geometry/Cargo.toml:20 (shape-checks, which depends on geometry, as precedent). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/115; crates/test-bodies/Cargo.toml:2 (crate name); crates/test-bodies/src/lib.rs:6 (Euler operators alone), :45 (MAX_MM = 1e6); crates/test-bodies/src/place.rs:32-37 (placement is a Frame; Place::new takes a tolerance), :19 (check_size); crates/test-bodies/src/blind_hole.rs:23-29 (a through hole has genus 1 and cannot be built; block_with_blind_hole); docs/plan.md:1651 (P4-20, the genus operator); crates/topology/Cargo.toml:24 and crates/test-bodies/Cargo.toml:13 (the cycle between topology and test-bodies); crates/geometry/Cargo.toml:20 (shape-checks, which depends on geometry, as precedent); docs/plan.md:1150 (G1, rigid transforms replace a placement type of our own). The rejected feature of topology, copies in examples/shared, always the default tolerance and no upper limit are the author's own, no source.

Edit (2026-12-13): task G1 kept the `Frame` as the placement and did not replace it. `RigidTransform::new(frame)` converts a placement into a transform when G2 needs one; `test-bodies::Place` still takes a `Frame`.
