## PR #160 — 2026-12-13

SS-1, a crease sample that rounds to the end of its span.
- An inner sample that rounds to the end of a span a few ulps long is read from inside the span (`Side::Before`), as the last sample is. Rejected: skipping the sample, which would lose the crease on a span that short; and reading it `Side::After`, which reads the next span and so compares the wrong two normals.
  Revisit: if a span's samples need a rule for ulp-wide spans beyond this; change the `inside` choice in `find_surface_creases` in crates/nurbs/src/crease.rs. Cheap to reverse: one condition and its test.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/160; find_surface_creases, crates/nurbs/src/crease.rs:267-268 (the inside rule, Side::Before); test a_break_one_ulp_before_the_end_is_sampled_inside_its_span at crates/nurbs/tests/surface_creases_nurbs.rs:172. The rejected skipping of the sample and reading it Side::After are the author's own, no source.
