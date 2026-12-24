## PR #278 — 2026-12-15

Chosen: bring `main` back into `gpullela/dev` through a branch cut from `main` and a normal PR, so that dev's history contains release 4's merge commit and the next release PR into `main` has no divergence. Rejected: a PR straight from `main`, which would let the decisions commit land on `main`'s side (the author's own reasoning). Revisit: never; this is the release routine.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/278 (body: the one commit main has that dev lacks); https://github.com/oakprow-labs/rcad-kernel/pull/277 (release 4, whose merge commit 971d700 is brought back); CLAUDE.md:28 ("If your branch falls behind main, merge main into it"). The rejected PR straight from main is the author's own, no source.
