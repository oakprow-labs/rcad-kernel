# 387. Compare with OCCT in a test-only crate

Status: accepted, 2026-12-24.

## Context

rcad's tests check volume and area against exact formulas and against a measure of our own in `test-bodies`. Few bodies with spline faces have a formula. design.md did not allow other kernels as an oracle, so that nothing is copied and every result can be reproduced from the repository. The draft of phase 5 lists "Comparing with other kernels" as rejected (its answer C7).

The separate public repository `oakprow-labs/gangplank` runs OCCT (Open CASCADE) on simple shapes of our own and writes text `.brep` files. The owner asked for an unpublished, test-only reader of those files, and for tests that compare rcad's volume, area and validity with OCCT's.

## Decision

- **The reader is a crate for tests only, `test-brep`.** It sits beside `test-bodies`, is never published and has no outside dependency. The test that keeps `test-bodies` a dev-dependency will cover it. rcad's public API does not change, and `.brep` stays among design.md's non-goals.
- **OCCT is a second opinion, in the tests that use `test-brep` and nowhere else.** An exact formula comes first wherever a shape has one. A difference is looked into, not taken as rcad's fault. Agreement is not proof.
- **The files and OCCT's numbers are stored in this repository,** with gangplank's commit and OCCT's version beside them. The tests run from the repository alone. Nothing of OCCT's is copied.
- **A difference passes when it is `<=` rcad's own returned error plus an allowance for the tolerances stored in the file.** K6 fixes the allowance, when OCCT's own error has been measured.
- **The work is a track of its own, K1 to K9, among the shared tracks.** Nothing waits for it. Spheres are a typed error until G6 is done.

## Rejected

All are the author's own, unless a source is given.

- A public module or crate that reads `.brep`. rcad would then have to support the format, against design.md's non-goals.
- Only the oracles design.md allowed until now, exact formulas above all. They cover few bodies with spline faces.
- OCCT as an oracle in any test. A result would then rest on a program that is not in the repository, for shapes that have a formula too.
- Running OCCT from rcad's own tests or CI. The tests would then need OCCT to be installed.
- An allowance chosen now. Nothing has been measured, so it could hide a small fault or fail a good body.
- Adding the crate to the CI lists in this PR. Cargo fails on a list that names a crate that does not exist.

## Consequences

- Making OCCT's numbers again takes gangplank and OCCT as well as this repository.
- The entries in ci.yml and nightly.yml come with the crate, in K1, which waits for the owner.
- The draft of phase 5 keeps its text. design.md and plan.md hold where they differ from it.

Revisit: if comparing with OCCT finds nothing, or costs more review time than it is worth; stop the track and delete the crate and its files. Cheap, since no library code may depend on it.

Revisit: if rcad's users should be able to read `.brep`; that needs a change to design.md's non-goals and a crate of its own. Not cheap: a public format has to be supported from then on.

## Sources

- docs/design.md: Non-goals, "Crate layout" and "Testing strategy" ("Independent oracles", and the new item after it).
- docs/plan.md: S2 (`test-bodies` and its dev-only test), G6 (`Sphere`, open), and track K.
- docs/drafts/phase-5.md: section 2, answer C7, and section 6, "Checking results without another kernel".
- crates/test-bodies/tests/dev_only.rs (the test that will cover `test-brep`); crates/topology/src/measure.rs (`Measure::error`, the returned error).
- [PR 249](https://github.com/oakprow-labs/rcad-kernel/pull/249) (area) and [PR 263](https://github.com/oakprow-labs/rcad-kernel/pull/263) (volume).
- https://github.com/oakprow-labs/gangplank, named by the owner and not opened for this PR.
- No other kernel's code or documentation was read, and no page about the `.brep` format.