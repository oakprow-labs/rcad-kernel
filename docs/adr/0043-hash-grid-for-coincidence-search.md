## PR #43 — 2026-12-12

`validate()` finds coincidence candidates on a hash grid of cells twice the
tolerance wide, keyed by the bits of the floored quotient. Rejected: sorting on
one axis, which is quadratic when vertices share that coordinate, and a
k-d tree, which is more code for the same result at this size. Rejected: cells
one tolerance wide, which rounding far from the origin can split.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/43; crates/topology/src/validate.rs:930-935 (Grid, cells twice the linear tolerance wide); :953 (Grid::cell, floored quotient); :962 (Grid::key, bits of the quotient); :1005 (candidate_pairs); :1043 (candidates_include_every_close_pair); :1068 (candidates_grow_with_the_vertices_not_their_square). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/43; crates/topology/src/validate.rs:930-935 (Grid, cells twice the linear tolerance wide); :953 (Grid::cell, floored quotient); :962 (Grid::key, bits of the quotient); :1005 (candidate_pairs); :1043 (candidates_include_every_close_pair); :1068 (candidates_grow_with_the_vertices_not_their_square); the PR body (stress test: 40k vertices sharing x took 659 ms in release and doubling n quadrupled it, which rejects sorting on one axis); the doc comment on `candidate_pairs` (rounding argument for cells twice the tolerance wide). The rejected k-d tree is the author's own, no source.
