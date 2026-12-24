## PR #29 — 2026-12-12

The coincidence boundary is tested on the gap as stored, found by stepping the
coordinate one float at a time. Rejected: adding the tolerance to the offset,
which rounds past the boundary at 1 and 1e6.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/29; crates/topology/tests/validate.rs:100-107 (`coincidence_boundary_is_the_tolerance_itself`, with the comment explaining why adding the tolerance to an offset fails); crates/numeric/src/coincidence.rs:37 (`coincident`, the gap as the library computes it). The rejected option is the author's own, with no source beyond that comment.
