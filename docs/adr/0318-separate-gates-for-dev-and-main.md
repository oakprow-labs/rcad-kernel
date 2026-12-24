## PR #318 — 2026-12-16

- Chose the middle option for the gates: `dev gate` needs changes, check, deny, test, test-release and test-i686; macOS and Windows still run on every PR and merge group but block only `main gate`. Rejected: trimming the macOS/Windows jobs (loses platform coverage the release needs) and keeping them blocking on dev (slow and flaky runners hold up every dev PR; the author's own reading of the cost).
- Chose to gate PRs into `main` on a `nightly-good-*` tag at exactly the PR head SHA, made only by a scheduled night. Rejected: letting a manual dispatch tag (a low-scale dispatch could tag a commit) and no nightly requirement on main (the nightly would only report, not protect).
- Chose to pin every action to a full commit SHA with a version comment. Rejected: version tags (a moved or compromised tag changes CI silently). Cost: pins go stale and are bumped by PR.
- Check names are `dev gate` and `main gate`, not `gate`, because voco-rs already has a check named `gate` and the watcher script is shared (author's own reasoning).
- Marker tags are dated and never moved, matching voco-rs. Rejected: one moving marker tag.

Revisit: if macOS or Windows failures start reaching main unseen, move them into `dev gate` in ci.yml (`gate.needs`, EXPECTED, SKIPPABLE); cheap to reverse. If the one-night wait before a PR into main is too slow, allow a dispatch with default scale to tag; one condition in the `tag` job.

Sources: GitHub Actions docs on `schedule` (default branch only) and security hardening (pin actions to a full-length commit SHA), docs.github.com/actions; cargo-mutants 27.1.0, mutants.rs (MIT); SHAs from `gh api repos/<owner>/<repo>/git/ref/...` on 2026-12-16 (see PR body).

Edit (2026-12-23): the macOS jobs no longer run on every PR and merge group; the owner asked to run them only for changes going into `main`, because macOS runners are in short supply. Windows is unchanged. To move macOS into `dev gate`, as the Revisit line says, first drop the into-`main` condition on `test-macos`. See the decisions entry of PR #367.

Edit (2026-12-24): Windows no longer runs on every merge group. A merge group for `gpullela/dev` skips it, with the other tests and the builds, when the PR's own run already passed on exactly the same files. `dev gate` passes with that proof when the test jobs it needs were skipped; `main gate` accepts no proof. See the decisions entry of PR #PRNUM.

Edit (2026-12-24): a `nightly-good-*` tag is now made only on the first attempt of a scheduled night, and only when the whole suite has also passed ten times over. A re-run of that night makes no tag. See the decisions entry of PR #PRNUM.
