## PR #352 — 2026-12-21

P5-31's round trip goes through the JSON of `BodyRecord`. The plan's "draft's section 8" was written for the AP242 round trip, and it now only says STEP was removed (`docs/drafts/phase-5.md` section 8; earlier text at `git show cef053a~1:docs/drafts/phase-5.md`). Its comparison list is kept: validate, the geometric check, counts, stable IDs, volume, area and sampled points of edges and faces. Parents, stored tolerances, links and face sense are compared as well, since our own format carries them.

Chosen: compare the two bodies through the public API, with points within the tolerance and measures within 1e-9 relative. The helper lives in `crates/kernel/tests/round_trip.rs`. Rejected (the author's own alternatives): comparing the two `BodyRecord`s for equality, which cannot see what saving drops and may differ in the last bits after a shape is rebuilt; and putting the helper in `test-bodies`, which would need `serde_json` as a normal dependency there.

Revisit: if a crate other than `kernel` needs the helper, move it to `test-bodies`. This is cheap to reverse, as it is test code only.

Edit (2026-12-27): PR #PRNUM moves the comparison to `test_bodies::same`, as the `Revisit` line has it. The step through JSON stays in `kernel`'s tests, so `test-bodies` does not need `serde_json`. Points are no longer all compared within the tolerance: vertices and splines are compared bit for bit, and other shapes within 1e-12 of the body's largest length.
