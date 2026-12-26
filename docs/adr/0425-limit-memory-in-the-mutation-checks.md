# 425. Limit the memory of a test process in the mutation checks

Status: accepted, 2026-12-26.

## Context

In a try-out run of the nightly, a mutation shard ended after 75 minutes with
"The hosted runner lost communication with the server"
([run 51901881099](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51901881099)).
It left no log, so the cause is not proven. Two mutants of its scope make tests
in `fit` allocate without end: `between` in `pcurve_bound.rs` returning
`Some(0.0)`, and `count == most` for `count > most` in `halved` in
`pcurve_fit.rs`. Which shard they are in is not known.

## Decision

- In [`.cargo/mutants.toml`](https://mutants.rs/cargo-args.html), a
  [target runner](https://doc.rust-lang.org/cargo/reference/config.html#targettriplerunner)
  starts every test process through `prlimit --as=1610612736`, 1.5 GiB.
  [nextest uses the same setting](https://nexte.st/docs/features/target-runners/).
- A test that reaches the limit aborts and fails, and the mutant counts as
  caught.
- The limit is 4.5 times the largest need measured, 342 MiB for one of 5,944
  tests run alone. Two mutants with four test processes each stay at about
  12 GiB on a runner with 16.

## Rejected

All are the author's own.

- 2 GiB or more: eight runaway processes could use all the runner's memory.
- `ulimit` or fewer test threads in the workflow: a protected file, and a
  change there counts only once it is on `main`.
- Skipping the two mutants: less would be checked, and others can do the same.
- Running the night again as it is: if a mutant was the cause, it ends the
  same way.

## Consequences

- If the runner was lost for another reason, this does not help.
- The limit holds for x86-64 Linux only and needs `prlimit` from util-linux.
  Without it the first test run fails, and so does the job.
- The compiler, cargo and nextest have no limit.
- Revisit: a normal test needs over 1 GiB; raise the limit, or run fewer tests
  at once.
