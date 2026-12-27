## PR #256 — 2026-12-14

All 173 earlier entries moved verbatim, byte for byte, out of `docs/decisions.md` into one file each, `docs/decisions/PR-<number>.md` (the two initial-commit entries are `before-initial-commit-1.md` and `-2.md`). `docs/decisions.md` is now only a pointer. Links and code comments that named an entry now name its file. The guard accepts the move because each removed entry's exact text exists in a file under `docs/decisions/`; a changed word or a deleted entry is still refused.

Rejected: leaving the old entries in the one file, because the conflict magnet stays and the graph reads one 150-entry file (author's own); a per-entry index in `decisions.md`, because every PR would edit it and conflict again (author's own); splitting by date or theme, because a PR number is what a reviewer and the graph look up (author's own).

Revisit: if the directory grows too large to browse, group by phase in subfolders; a script move like this one, links fixed with it.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/256; docs/decisions.md:3 (the pointer that replaces the old body); crates/numeric/src/tolerance.rs:60 (a code comment now naming docs/decisions/before-initial-commit-2.md). The rejected one-file layout, per-entry index and split by date or theme are the author's own, no source.
