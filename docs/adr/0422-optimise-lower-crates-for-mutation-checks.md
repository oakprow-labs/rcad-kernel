# 422. Optimise the lower crates for the mutation checks

Status: accepted, 2026-12-26.

## Context

A shard of the nightly mutation check hit its 300 minute limit
([run 51773464282](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51773464282)),
and the next scope is larger. The scheduled workflow is the one on `main`, but
cargo-mutants reads
[`.cargo/mutants.toml`](https://mutants.rs/cargo-args.html) from the commit it
tests. Each mutant rebuilds and tests only its own package
([workspaces](https://mutants.rs/workspaces.html)).
`additional_cargo_args` is added to both the build and the test command
([cargo.rs](https://github.com/sourcefrog/cargo-mutants/blob/v27.1.0/src/cargo.rs)),
and nextest passes `--config` on to Cargo
([cargo_cli.rs](https://github.com/nextest-rs/nextest/blob/cargo-nextest-0.9.152/cargo-nextest/src/cargo_cli.rs)).
The test profile inherits the
[package overrides](https://doc.rust-lang.org/cargo/reference/profiles.html#overrides)
of the dev profile.

## Decision

- Build `numeric`, `geometry`, `records`, `shape-checks`, `nurbs` and
  `topology` at opt-level 1. The other crates stay at 0, so their mutants
  rebuild as fast as before.
- Turn debug info off.
- Use [round-robin sharding](https://mutants.rs/shards.html).

Kernel tests take about a quarter of the CPU time they took at opt-level 0.
Debug assertions, overflow checks, mutants, tests and timeout settings are
unchanged.

## Rejected

- Every crate at opt-level 1 or 2: each kernel mutant would cost 38 to 50 CPU
  seconds to rebuild instead of 7.
- Opt-level 2 for the listed crates: kernel tests were no faster than at 1,
  and CI already tests every change at 1.
- `topology` left at 0: its own mutants would rebuild faster (10 CPU seconds
  instead of about 50) but test more slowly (about 100 instead of 54), and
  kernel tests, which many more mutants run, took about a third longer.
- `construct`, `intersect` and `fit` at 1 as well: one run showed no gain for
  kernel tests.
- Consecutive shards: one shard would get most of the kernel mutants.
- Dropping mutants or excluding files: less would be checked.
- Profiles in `Cargo.toml`, nextest settings or the workflow: protected files,
  and a workflow change counts only once it is on `main`.

## Consequences

- The estimate is about 200 to 250 minutes per shard for the next run, 260 or
  more in a bad case, against a limit of 300. It has not been run.
- Each shard's first test run now covers every mutated crate. The automatic
  timeout, five times that run, is likely about 900 s in each shard, so a
  mutant that never ends can cost more than in a shard that had 493 s.
  nextest still ends a single hung test after 10 minutes.
- A mutant in a listed crate takes longer to rebuild.
- A local `cargo mutants` run uses the same settings.
- Revisit: a shard takes over 250 minutes, or a mutant's result differs with
  the opt-level; add shards in the nightly workflow, or change the list in
  `.cargo/mutants.toml`.

Edit (2026-12-26): in the first try-out run
([run 51901881099](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51901881099))
one shard lost its runner after 75 minutes. PR #425 gives each test process
a memory limit.

Edit (2026-12-27): PR #470 also builds `fit`, `intersect` and `construct` at opt-level 1. These crates have since gained slow tests of their own: those of `intersect` took 287 CPU seconds and now take 105. For kernel tests the gain is still small (445 to 406 CPU seconds). `kernel` stays at 0.
