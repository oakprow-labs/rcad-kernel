#!/usr/bin/env python3
"""The checks and the upload of .github/workflows/release.yml. Each check passes or refuses."""

import graphlib
import http.client
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request

from first_publish import OWNER, NoRedirect, Refused, check_name, load


def crates(metadata):
    """The one version of the crates to release, and their names, each after the ones it needs."""
    members = {
        package["name"]: package
        for package in metadata["packages"]
        if package["id"] in metadata["workspace_members"]
        and (package["publish"] is None or "crates-io" in package["publish"])
    }
    for name in members:
        check_name(name)
    versions = {package["version"] for package in members.values()}
    if len(versions) != 1:
        raise Refused(f"the crates to publish must share one version, found {sorted(versions)}")
    [version] = versions
    if not re.fullmatch(r"\d+\.\d+\.\d+(-[0-9A-Za-z.-]+)?", version):
        raise Refused(f"not a version this workflow accepts: {version!r}")
    # cargo leaves out a dev-dependency that has a path and no version ("*").
    needs = {
        name: sorted(
            dependency["name"]
            for dependency in members[name]["dependencies"]
            if dependency["name"] in members and not (dependency["kind"] == "dev" and dependency["req"] == "*")
        )
        for name in sorted(members)
    }
    try:
        return version, list(graphlib.TopologicalSorter(needs).static_order())
    except graphlib.CycleError as error:
        raise Refused(f"these crates need each other: {error.args[1]}") from error


def check_tag(tag, metadata):
    version, _ = crates(metadata)
    if tag != f"v{version}":
        raise Refused(f"the tag {tag!r} must be v{version}, the version in Cargo.toml")


def check_environment(environment, policies):
    reviewers = [
        (entry["type"], entry["reviewer"].get("login"))
        for rule in environment.get("protection_rules", [])
        if rule["type"] == "required_reviewers"
        for entry in rule.get("reviewers", [])
    ]
    if reviewers != [("User", OWNER)]:
        raise Refused(f"the environment must have {OWNER} as its only required reviewer")
    if environment.get("can_admins_bypass") is not False:
        raise Refused("the environment must not let administrators bypass its rules")
    if environment.get("deployment_branch_policy") != {"protected_branches": False, "custom_branch_policies": True}:
        raise Refused("the environment must be limited to selected tags")
    allowed = [(policy["name"], policy.get("type")) for policy in policies.get("branch_policies", [])]
    if policies.get("total_count") != 1 or allowed != [("v*", "tag")]:
        raise Refused("the environment must allow the tags v* and nothing else")


def get(path, open_url):
    """The JSON that crates.io answers, or None for 404. Anything else is refused."""
    # crates.io allows one request a second: https://crates.io/data-access
    time.sleep(1)
    repository = os.environ.get("GITHUB_REPOSITORY", "local")
    request = urllib.request.Request(
        f"https://crates.io/api/v1/crates/{path}",
        headers={"User-Agent": f"release (https://github.com/{repository})"},
    )
    try:
        with open_url(request, timeout=30) as response:
            if response.status != 200:
                raise Refused(f"crates.io answered {response.status} for {path}")
            return json.load(response)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise Refused(f"crates.io answered {error.code} for {path}") from error
    except (OSError, http.client.HTTPException, ValueError) as error:
        raise Refused(f"crates.io gave no usable answer for {path}: {error}") from error


def is_published(name, version, open_url):
    """Whether our crate has this version on crates.io; None if the crate is not there at all."""
    try:
        crate = get(name, open_url)
        if crate is None:
            return None
        # crates.io answers for `a_b` when asked for `a-b`.
        if crate["crate"]["name"] != name:
            raise Refused(f"crates.io has {crate['crate']['name']!r} in place of {name}")
        owners = get(f"{name}/owners", open_url)
        if owners is None or not any((o["kind"], o["login"]) == ("user", OWNER) for o in owners["users"]):
            raise Refused(f"{name} on crates.io is not owned by {OWNER}")
        found = get(f"{name}/{version}", open_url)
        if found is not None and found["version"]["num"] != version:
            raise Refused(f"crates.io answered with another version for {name} {version}")
        return found is not None
    except (KeyError, TypeError) as error:
        raise Refused(f"crates.io gave an answer for {name} that this script cannot read") from error


def plan(metadata, open_url):
    """The crates whose version is not on crates.io yet, in the order to publish them."""
    version, names = crates(metadata)
    published = {name: is_published(name, version, open_url) for name in names}
    missing = [name for name in names if published[name] is None]
    if missing:
        raise Refused(
            f"not on crates.io at all: {', '.join(missing)}. "
            "Run the `First publish` workflow for each first (docs/RELEASING.md)"
        )
    return [name for name in names if not published[name]]


def publish(names, metadata, open_url, run=subprocess.run):
    version, order = crates(metadata)
    if not names or not set(names) <= set(order):
        raise Refused(f"not a list of crates to publish: {names}")
    for name in order:
        if name not in names:
            continue
        published = is_published(name, version, open_url)
        if published is None:
            raise Refused(f"{name} is not on crates.io at all any more")
        if published:
            print(f"{name} {version} is on crates.io already: skipped", flush=True)
            continue
        # The dry run has built it. No build here, beside the token.
        if run(["cargo", "publish", "-p", name, "--no-verify"]).returncode != 0:
            raise Refused(
                f"{name} {version} failed. `Re-run failed jobs` goes on from here and skips what is on crates.io"
            )


def report(names):
    if names:
        text = f"To publish, in this order: {', '.join(names)}"
    else:
        text = "Nothing to publish: crates.io has this version of every crate."
    print(f"::notice::{text}")
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as file:
        file.write(f"{text}\n")
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as file:
        file.write(f"crates={' '.join(names)}\n")


def main(arguments):
    open_url = urllib.request.build_opener(NoRedirect).open
    try:
        match arguments:
            case ["tag", tag]:
                check_tag(tag, json.load(sys.stdin))
            case ["environment", environment, policies]:
                check_environment(load(environment), load(policies))
            case ["plan"]:
                report(plan(json.load(sys.stdin), open_url))
            case ["publish", *names]:
                publish(names, json.load(sys.stdin), open_url)
            case _:
                raise Refused("usage: release.py tag TAG | environment FILE FILE | plan | publish NAME...")
    except Refused as refusal:
        print(f"::error::{refusal}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
