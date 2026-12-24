## PR #368 — 2026-12-23

Chosen: the volume flip tests try the failing call's summed error as the target (and the floats beside it), with bisection as the fallback. Rejected (the author's own): asserting the flip is exactly at that sum with no fallback, since a face's error depends on its share and another platform could flip elsewhere; also rejected: a wider nextest time limit, as `.config/nextest.toml` is protected and the tests would stay slow.

Sources: `flip` in crates/topology/tests/volume.rs; `total()` and `face_measure()` in crates/topology/src/measure.rs; docs/decisions/PR-285.md; nightly run 51035001796.
