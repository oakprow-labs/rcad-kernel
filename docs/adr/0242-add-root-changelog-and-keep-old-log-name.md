## PR #242 — 2026-12-14
A root CHANGELOG.md, one line per PR, links docs/decisions.md; chosen at GP's request. Rejected: renaming decisions.md to CHANGELOG.md, since the guard and scripts name it and its entries record rejected alternatives and Revisit lines, which a changelog line does not.
Revisit: if the two files drift into repeating each other; merge them by one rename plus script changes (guard.sh, openpr.sh, CLAUDE.md).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/242; CHANGELOG.md:46 (the #242 line); CHANGELOG.md:5 (entries now point to docs/decisions/PR-<number>.md); docs/decisions.md:3 (now a pointer to docs/decisions/). The rejected renaming of decisions.md to CHANGELOG.md is the author's own, no source.
