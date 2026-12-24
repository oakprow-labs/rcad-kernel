# 374. Run OpenSSF Scorecard weekly without publishing

Status: accepted, 2026-12-23.

## Context

[OpenSSF Scorecard](https://github.com/ossf/scorecard) rates how a repository is run: branch rules, pinned actions, token permissions and so on. This repository is public, and a ruleset protects `main`.

## Decision

- Scorecard runs on `main` once a week, or by hand, in its own workflow, [scorecard.yml](../../.github/workflows/scorecard.yml).
- **Nothing is published.** `publish_results` is false and there is no badge. The findings go to a run artifact, kept for 30 days, and to code scanning.
- **`GITHUB_TOKEN` only.** Scorecard's docs say it [can read rulesets](https://github.com/ossf/scorecard/blob/v5.7.0/docs/checks.md#branch-protection).
- **A schedule and a manual run** are the only triggers.
- **The findings are also uploaded to code scanning.** GitHub's docs [name no setting to turn on](https://docs.github.com/en/code-security/how-tos/find-and-fix-code-vulnerabilities/integrate-with-existing-tools/upload-sarif-file) for a public repository. The upload is the last step, so a refused upload still leaves the artifact. It is given [one file](https://github.com/github/codeql-action/blob/536ab0cf61cdc964bbc218ac93b5274e7c297b2c/src/upload-lib.ts#L623), so it never runs the CodeQL command line tool, whose [terms](https://github.com/github/codeql-action/blob/536ab0cf61cdc964bbc218ac93b5274e7c297b2c/README.md#license) do not cover this repository. The note says that the action itself "may be used on open source projects hosted on GitHub"; this is read as coming from the tool's terms, so as not applying when the tool is not run.
- **One job**, as in the action's [example workflow](https://github.com/ossf/scorecard-action/blob/df56f2da613afd0cc697279be0dc6885df9bce34/examples/scorecard.yml).
- **`cache-mode: none`.** The job uses no cache. Without the key, a scheduled or manual run on `main` [may write the caches](https://docs.github.com/en/actions/reference/workflows-and-actions/dependency-caching) that CI restores. The example sets it too.
- **The report is SARIF**, the format that code scanning takes.
- **The action is v2.6.0** ([Apache-2.0](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/LICENSE)), pinned by commit. It runs Scorecard v5.7.0, which fixes [six advisories](https://github.com/ossf/scorecard/security/advisories) in earlier versions.

## Rejected

- `publish_results: true`. It [sends the results to the Scorecard API and writes a permanent entry in a public log](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/signing/signing.go), and it [needs `id-token: write`](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/README.md).
- A [personal access token](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/docs/authentication/fine-grained-auth-token.md). It would add only two things: the admin-only settings of classic branch protection, which is not used here, and the experimental Webhooks check.
- Also running on each push to `main`, as the example does. The action does not need it, and `main` changes only at a release.
- The `branch_protection_rule` trigger, also in the example. GitHub [documents it](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows) for classic rules only.
- A second job for the upload, so that the container's token could write nothing (the author's own). It needs another action and a shape that the action's authors do not document, and it would guard only the alerts.
- Leaving out `cache-mode` (the author's own), because [actionlint 1.7.12 and older report the key as unknown](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/README.md#workflow-linters). CI does not run actionlint.
- JSON instead of SARIF. JSON lists every check that ran, with its score, but it cannot go to code scanning.

## Consequences

- The workflow has not been run. It [works only from the default branch](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/options/options.go), so it starts once it is on `main`.
- The results are not private. The action also [prints them in the job log](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/internal/scorecard/format.go#L54), and no input turns that off. On a public repository anyone signed in to GitHub can [read the log](https://docs.github.com/en/actions/how-tos/monitor-workflows/use-workflow-run-logs) and [download the artifact](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/download-workflow-artifacts).
- With SARIF, the experimental SBOM and Webhooks checks cannot be turned on. The action's [policy file](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/policies/template.yml) does not list them, and the run would [stop with an error](https://github.com/ossf/scorecard/blob/v5.7.0/pkg/scorecard/sarif.go).
- The commit pins the action but not its container, which is [named by tag](https://github.com/ossf/scorecard-action/blob/23f22cd43608bae7a1f1fa2603d7314dee9538a5/action.yaml). The options are in [enhancements.md](../enhancements.md).
- Revisit: the project owner wants a badge or a public score; set `publish_results: true` and add `id-token: write` in `.github/workflows/scorecard.yml`. The change is cheap, but an entry in the public log cannot be removed.
- Revisit: `main` moves to classic branch protection; save a fine-grained token with `Administration: Read-only` as a repository secret and pass it as `repo_token` in `.github/workflows/scorecard.yml`. The edit is cheap. The cost is the token: the project owner has to create it and renew it about once a year, because by default an organization's fine-grained tokens must [expire within 366 days](https://docs.github.com/en/organizations/managing-programmatic-access-to-your-organization/setting-a-personal-access-token-policy-for-your-organization#enforcing-a-maximum-lifetime-policy-for-personal-access-tokens).

Sources: the pages linked above, read on 2026-12-23. The scorecard-action files are those of v2.6.0, except the example workflow, which is from a later commit; the Scorecard files are those of v5.7.0, and the codeql-action files those of v4.39.7.
