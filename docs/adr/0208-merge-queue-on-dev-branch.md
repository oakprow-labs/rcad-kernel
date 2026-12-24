## PR #208 — 2026-12-13

Merge queue on gpullela/dev: CI runs once per queued PR or batch, on the PR merged with the branch as it will land. Rejected: requiring every PR head to contain dev before merging (a catch-up commit and a second CI run each time dev moves); merging when behind if the catch-up would change no file the PR touched (the combination is only tested after it lands); our own batching script (the same thing as the queue, with more moving parts).
Revisit: if queue runs are slower than PR runs or the queue stalls; turn the queue off in the ruleset and restore the head-contains-dev check in mergepr.sh. Cheap either way.


Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/208 (its body describes the queue and the settings steps); .github/workflows/ci.yml:12 (the merge_group trigger that lets CI run on the queued merge). The rejected head-contains-dev requirement, merging when behind if no touched file changes, and a custom batching script are the author's own, no source.

Edit (2026-12-24): the queue still runs `check`, `deny` and `dev gate` on every merge, but it skips the tests and builds when the PR's own run already passed on exactly the same files. See the decisions entry of PR #PRNUM.
