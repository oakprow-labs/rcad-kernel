# Releasing

How a crate gets to crates.io: its [first version](#a-new-crates-first-publish) through the `First publish` workflow, every [later version](#later-versions) through `Release`. A publish cannot be undone: a yanked version still exists, but new projects no longer pick it.

Nine crates are set so that they may be published: `rcad-numeric`, `rcad-geometry`, `rcad-records`, `rcad-nurbs`, `rcad-topology`, `rcad-fit`, `rcad-construct`, `rcad-intersect` and `rcad-kernel`. `shape-checks` and `test-bodies` set `publish = false`, so neither workflow publishes them. When to publish is the project owner's decision ([CLAUDE.md](../CLAUDE.md), "Publishing"). Anyone with write access can start the workflows, but only the owner can approve an upload.

## The order for the nine
Each crate comes after the ones it needs:

1. `rcad-numeric`
2. `rcad-geometry`
3. `rcad-nurbs`
4. `rcad-records`
5. `rcad-fit`
6. `rcad-construct`
7. `rcad-topology` (needs `rcad-construct` and `rcad-fit` for its tests and examples)
8. `rcad-intersect`
9. `rcad-kernel`

The dev-dependencies on `shape-checks` and `test-bodies` name a path and no version, so `cargo publish` leaves them out. The tests in a published package that use them, or that read files outside the crate's folder, do not build there.

Before the first publish, `cargo package --workspace --exclude shape-checks --exclude test-bodies` packages the nine and builds each against the others' packages, without crates.io.

Each published crate's folder has `LICENSE` and `NOTICE` links to the root files, so both are in its package. A new crate needs both. All packages carry the root `README.md`, so its links are absolute. The `rcad-topology` package leaves out the `make_bodies` example, which builds with `test-bodies`. `crates/topology/tests/package_contents.rs` checks the files, the links and the example.

## A new crate's first publish
crates.io only takes [trusted publishing](https://crates.io/docs/trusted-publishing) for a crate it already has, so a new crate needs a token once. The `First publish` workflow uses it for that one publish. It never adds a version to a crate that is already there.

### Set up once
Do this before the first run.

1. In the repository settings, under Environments, make `crates-io-first-publish`:
   - Required reviewers: `gpullela` and nobody else. Leave "Prevent self-review" off.
   - Deployment branches and tags: "Selected branches and tags", with one branch rule, `main`.
   - Turn off "Allow administrators to bypass configured protection rules".
2. Make a new crates.io token with the `publish-new` scope only, a short expiry and, if you can, a crate name pattern.
3. Save it as the secret `CARGO_REGISTRY_TOKEN` of that environment. An organisation or repository secret of the same name also works, but the environment does not hold it back: any workflow on any branch can read it without an approval ([GitHub on secrets](https://docs.github.com/en/actions/reference/security/secure-use)).

The workflow refuses to go on if the environment is missing or set up otherwise, because GitHub [creates a missing environment without any protection](https://docs.github.com/en/actions/how-tos/deploy/configure-and-manage-deployments/manage-environments). It does not check the bypass setting.

### For each new crate
1. Check the name. A crate of ours is named `rcad-` and its folder's name.
2. Get the crate into `main`, set so that it may be published, with CI green.
3. Every crate of ours that it depends on, also for development with a version, must already be ours on crates.io at that version. So publish in dependency order. The new crate is built against those published crates, not against the code on `main`.
4. Run `First publish` by hand on `main` and give the crate's name. It checks everything, does a dry run and then waits for approval. Approve it.
5. If the run fails at or after the upload, look on crates.io before you run it again: the crate may be there.
6. Add the trusted publisher for it on crates.io, as in [Set up once](#set-up-once-1) below. Without it, its next version cannot go out.

crates.io lets one user create five new crates at once, then [one every ten minutes](https://github.com/rust-lang/crates.io/blob/main/src/rate_limiter.rs).

A new crate and the raised version usually reach `main` together, and then the two workflows wait for each other: `Release` stops because the crate is missing, and `First publish` fails because the crates it needs are not out at that version. So release a new crate with `publish.workspace = true` first, while no published crate needs it. After that release set `publish = true` on `main` without raising the version, and run `First publish`. Published crates may need it from the next version on.

## Later versions
[release.yml](../.github/workflows/release.yml) publishes the new version of all the crates, each after the ones it needs. It uses trusted publishing: crates.io gives the run a token for 30 minutes, and none is stored.

### Set up once
Make the environment before the first `v*` tag is pushed, also if that tag has nothing left to publish.

1. In the repository settings, under Environments, make `crates-io`:
   - Required reviewers: `gpullela` and nobody else. Leave "Prevent self-review" off.
   - Deployment branches and tags: "Selected branches and tags", with one rule: ref type "Tag", name pattern `v*`.
   - Turn off "Allow administrators to bypass configured protection rules". This workflow does check it.
2. For each crate, after its first publish, open its page on crates.io, then Settings:
   - Under "Trusted Publishing", click "Add". Publisher `GitHub`, repository owner `oakprow-labs`, repository name `rcad-kernel`, workflow filename `release.yml`, environment name `crates-io`.
   - Then tick "Require trusted publishing for all new versions".
3. Recommended: in the repository settings, under Rules, Rulesets, make a tag ruleset for `v*` that restricts creations, updates and deletions, with only the owner on the bypass list. Without it anyone with write access can push a version tag. The upload would still wait for the owner.

The workflow cannot see step 2. A crate without it fails at its upload.

### Each release
1. Raise `version` in the root `Cargo.toml`, and the versions of our crates under `[workspace.dependencies]`. Get that into `main` and wait until CI on `main` is green.
2. Run `Release` by hand on `main`. This rehearsal does every check and the dry run, and uploads nothing. If the environment is wrong it shows the error and goes on; a tag stops there.
3. The owner pushes the tag, `v` and the version, on that commit.
4. `Release` checks the tag, `main`, CI and the environment, and asks crates.io about each crate. A crate that crates.io does not have at all stops the run before any upload: it needs its first publish. If every crate has this version already, the run ends green and asks for nothing.
5. It does the dry run of the crates that are left. Only if that passes does it ask for the approval. Look at the list of crates on the run's page, then approve.

`Cargo.lock` is not committed, so each job picks the newest dependency versions that fit. The upload does not build, so a dependency version released after the dry run is not tested with ours. The code in the packages is the same, and a project that uses them picks its own versions anyway.

### If it stops half way
Crates that are out stay out, and they work, because each went out after the ones it needs. Fix the cause (a missing trusted publisher, crates.io not answering), then click "Re-run failed jobs" and approve again. The run asks crates.io about each crate and skips what is out. GitHub allows a re-run for 30 days.

If the fix needs a new commit, this version cannot be finished: raise the version and release that.

### A security fix
1. Work on the fix in the private advisory, not in a public branch.
2. Release it as a new version, by the same steps and checks. There is no faster way round them. The fix is public once it is in a pull request here, so do the rest without a break.
3. Once it is on crates.io, publish the advisory with the fixed version in it. If the hole is serious, the owner yanks the affected versions: on crates.io, or `cargo yank --version <version> <crate>`.
