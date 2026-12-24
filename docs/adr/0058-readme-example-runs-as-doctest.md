## PR #58 — 2026-12-12

The README's Rust example runs as a doctest, and docs/readme-guide.md makes that a rule. Rejected: an untested snippet, which drifts silently from the API. Test counts and task tallies stay in STATUS.md, not the README, so the front page has nothing to go stale.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/58; docs/readme-guide.md:44-50 (Rust blocks run as doctests); crates/topology/src/lib.rs:46 (README doctest hook via `include_str!`); CLAUDE.md:65-66 (README section requires doctests); docs/readme-guide.md:58-59 (test counts kept in STATUS.md); README.md:113 (doctest prevents API drift). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/58; docs/readme-guide.md:44-50 (Rust blocks run as doctests); crates/topology/src/lib.rs:46 (README doctest hook via `include_str!`); CLAUDE.md:65-66 (README section requires doctests); docs/readme-guide.md:58-59 (test counts kept in STATUS.md); README.md:113 (doctest prevents API drift).
