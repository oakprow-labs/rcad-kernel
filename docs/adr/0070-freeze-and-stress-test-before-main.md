## PR #70 — 2026-12-12
- Before a phase PR into `main`, the development branch freezes and the frozen commit is stress-tested; other work waits on side branches. Rejected: branch protection on the development branch, which the owner judged unnecessary for a rule agents follow, and leaving dev open, where the `main` PR's contents would shift under review.
- AGENTS.md only points to CLAUDE.md. Rejected: duplicating the rules, which would drift.
Revisit: if a freeze is broken by accident, add branch protection on the development branch (a repo setting the owner controls).

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/70; CLAUDE.md:36-52 (the freeze rule); AGENTS.md:3-5 (points to CLAUDE.md). The rejected options (branch protection, leaving dev open, duplicating the rules) are the author's own.
