# 430. The nightly report opens its own issue

Status: accepted, 2026-12-26.

## Context

The nightly report wrote to the issue whose number is in the repository variable `NIGHTLY_ISSUE`. The variable was never set. So the report job failed, on good nights too, and every nightly run showed as failed.

The workflow is a protected file, so this change is the owner's to approve with this PR.

## Decision

- The report finds its issue by itself: the oldest issue, open or closed, that `github-actions[bot]` wrote with the hidden marker `<!-- nightly-issue -->` in its body. Pull requests do not count.
- On a bad night, or with surviving mutants, it creates that issue, titled "Nightly CI", if there is none.
- A fully green night closes the issue if it is open. It creates nothing.
- If the issues cannot be listed, the job fails and creates nothing.
- `NIGHTLY_ISSUE` is no longer read.

## Rejected

- Setting the variable by hand, with an issue opened by a person. It needs no code change and would work from the next night. But it is a setting outside the repository that was missed once, and it has to be set again if the issue is replaced.

The rest are the author's own.

- Finding the issue by its title. Anyone can open an issue with that title.
- The `creator` filter of the list, to read fewer pages. The author and the marker are checked on each issue anyway, and a wrong filter value could hide the issue and lead to a second one.
- A new issue for each bad night. The reports of one problem would be spread over many issues.
- Creating the issue on a green night too. There is nothing to report.

## Consequences

- GitHub runs the schedule with the workflow file on `main`, so this starts with the first night after the next release.
- The search reads every issue and pull request of the repository, 100 to a page. It runs once a night.
- If someone removes the marker from the issue's body, the next bad night opens a new issue.
- A bad manual run can create the issue, as it could already write to it.
  Revisit: if the owner wants to choose the issue; read the number from a variable again in the `report` job of .github/workflows/nightly.yml, and search only when it is empty. Cheap.

## Sources

- GitHub Docs, [list repository issues and create an issue](https://docs.github.com/en/rest/issues/issues) (the list includes pull requests, marked by `pull_request`).
- GitHub Docs, [events that trigger workflows](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows) (the schedule runs on the default branch).
- A nightly run whose report failed: [run 51568301099](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51568301099).
- .github/workflows/nightly.yml, the `report` job; docs/adr/0398-the-suite-passes-ten-times-each-night.md.
