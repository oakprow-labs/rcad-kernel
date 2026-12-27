## PR #360 — 2026-12-22

Follow-up to P4-19: the area and volume of a face with a side collapsed at constant `u`.

- **A marker's path is one more side of its loop** in `plan`, run the way the marker says, just before the halfedge it is on (crates/topology/src/measure.rs). Area and volume share `plan`, so both are fixed. Rejected, from docs/enhancements.md as PR 359 wrote it: an error for a loop with a marker at constant `u`, which refuses a face that can be measured. This replaces PR 249's rejection of a separate rule for markers: the rule is the same, on one more side.
- **Markers at constant `v` go through the same code,** though they add nothing. Rejected, the author's own: skipping them, which needs a test for "constant" and saves only time.
  Revisit: if the extra side shows up in a profile of spheres or cones; skip a path whose `v` does not change, in `plan`. Cheap.
- **The reference `u` stays that of the loop's first halfedge,** so results for faces without markers, or with markers at constant `v`, keep every bit. Rejected, the author's own: starting from the marker's path, which changes the last bits.
- **A missing marker is not detected here.** At constant `u` the measure is then wrong and its error does not show it; docs/usage.md says so. Rejected, the author's own: checking in the measure that the loop closes, which is the open decision "A loop that does not close in (u, v) is measured as given" in docs/enhancements.md.
- **Found and not fixed here,** both in docs/enhancements.md: the oracle `test_bodies::measure` does not read markers, and `crossings` misses a surface break exactly at the end of one of its 16 steps. Fixing the second changes the last bits of results for unmarked faces, so it needs a PR of its own.
  Revisit: the oracle, before a test uses it on a body collapsed at constant `u` or near a pole or an apex; crates/test-bodies/src/measure.rs. Cheap.

Sources: Green's theorem along the loops, [docs/decisions/PR-249.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0249-measure-area-on-exact-shapes.md); the marker and its direction, [docs/decisions/PR-351.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0351-collapsed-side-marker-on-halfedge.md); inversion of a marker, [docs/decisions/PR-355.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0355-operators-refuse-marked-corners.md); where the fault was found, [PR 359](https://github.com/oakprow-labs/rcad-kernel/pull/359); the open limits, [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/enhancements.md); tests, crates/topology/tests/area_collapsed_sides.rs. No other kernel was consulted.

Edit (2026-12-27): PR #PRNUM closes the step a missing marker leaves by a straight segment, so at constant `u` the measure is now right without it, except where the path is more than half a turn of a surface that closes on itself in `v`.
