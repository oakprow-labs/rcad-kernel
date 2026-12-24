## PR #255 — 2026-12-14

`CLAUDE.md` (the Decisions log section, two lines) and `CONTRIBUTING.md` (one link) now send contributors to `docs/decisions/PR-<number>.md`, as the per-PR split of PR #254 requires. Rejected: leaving them pointing at `docs/decisions.md`, where the guard refuses new entries (author's own).

Revisit: none expected; the text is a pointer, cheap to change in the same two files.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/255; CLAUDE.md:71 (Decisions log names docs/decisions/PR-<number>.md); CONTRIBUTING.md:30 (link to docs/decisions/); https://github.com/oakprow-labs/rcad-kernel/pull/254 (the per-PR split). The rejected option of leaving the pointers at docs/decisions.md is the author's own, no source.
