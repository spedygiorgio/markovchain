#!/usr/bin/env python3
"""Gate of cran-release.yaml: is master green?

For each required workflow, the run that covers the commit being packaged
must have succeeded:

* if the workflow ran on that commit, that run is used;
* otherwise the latest run on master whose commit is an ancestor of it is
  used, provided that the files changed since then would not have triggered
  the workflow (its `paths` / `paths-ignore` filters on push). If they would
  have, the workflow is missing for the current code and the gate fails.

A run still queued or in progress also makes the gate fail.

Needs: gh (authenticated through GH_TOKEN) and mikefarah's yq (both are
preinstalled on the GitHub-hosted Ubuntu runners).

Usage: cran_gate.py <owner/repo> <sha> <workflow file> [<workflow file> ...]
"""

import json
import os
import re
import subprocess
import sys

MAX_RUNS = 100  # runs inspected per workflow


def gh(path):
    out = subprocess.run(["gh", "api", path], check=True,
                         capture_output=True, text=True).stdout
    return json.loads(out)


def glob_to_regex(pattern):
    """GitHub filter pattern -> regex (`*` stops at `/`, `**` does not)."""
    rx = ""
    i = 0
    while i < len(pattern):
        c = pattern[i]
        if pattern.startswith("**", i):
            rx += ".*"
            i += 2
            continue
        if c == "*":
            rx += "[^/]*"
        elif c == "?":
            rx += "[^/]"
        else:
            rx += re.escape(c)
        i += 1
    return re.compile(rx + r"\Z")


def push_filter(workflow_file):
    """(kind, patterns) of the push trigger; kind in {None, 'paths', 'paths-ignore'}."""
    doc = json.loads(subprocess.run(
        ["yq", "-o=json", ".", workflow_file],
        check=True, capture_output=True, text=True).stdout)
    on = doc.get("on", doc.get(True, {})) or {}
    push = on.get("push") if isinstance(on, dict) else None
    if not isinstance(push, dict):
        return None, []
    for kind in ("paths", "paths-ignore"):
        if kind in push:
            return kind, push[kind]
    return None, []


def would_trigger(files, kind, patterns):
    if kind is None:
        return bool(files)
    rxs = [glob_to_regex(p) for p in patterns if not p.startswith("!")]
    if kind == "paths":
        return any(any(r.match(f) for r in rxs) for f in files)
    return any(not any(r.match(f) for r in rxs) for f in files)


def check_workflow(repo, sha, wf):
    name = os.path.basename(wf)
    runs = gh(f"repos/{repo}/actions/workflows/{name}/runs"
              f"?branch=master&per_page={MAX_RUNS}")["workflow_runs"]
    on_head = [r for r in runs if r["head_sha"] == sha]
    if on_head:
        run = on_head[0]  # most recent first
        if run["status"] != "completed":
            return False, f"{name}: run on {sha[:7]} still {run['status']} ({run['html_url']})"
        if run["conclusion"] != "success":
            return False, f"{name}: run on {sha[:7]} ended with '{run['conclusion']}' ({run['html_url']})"
        return True, f"{name}: success on {sha[:7]} ({run['html_url']})"

    kind, patterns = push_filter(wf)
    for run in runs:
        if run["status"] != "completed":
            continue
        cmp = gh(f"repos/{repo}/compare/{run['head_sha']}...{sha}")
        if cmp["status"] not in ("ahead", "identical"):
            continue  # not an ancestor of the commit being packaged
        files = [f["filename"] for f in cmp.get("files", [])]
        if len(files) >= 300 or would_trigger(files, kind, patterns):
            return False, (f"{name}: no run covers {sha[:7]}; files changed since "
                           f"{run['head_sha'][:7]} need it. Run the workflow on master "
                           "(Actions > Run workflow) and try again.")
        if run["conclusion"] != "success":
            return False, (f"{name}: last relevant run ({run['head_sha'][:7]}) ended with "
                           f"'{run['conclusion']}' ({run['html_url']})")
        return True, (f"{name}: success on {run['head_sha'][:7]}, later changes do "
                      f"not affect it ({run['html_url']})")
    return False, f"{name}: no completed run found on master"


def main():
    repo, sha, workflows = sys.argv[1], sys.argv[2], sys.argv[3:]
    ok_all = True
    lines = []
    for wf in workflows:
        ok, msg = check_workflow(repo, sha, wf)
        ok_all &= ok
        lines.append(("✅ " if ok else "❌ ") + msg)
        print(("" if ok else "::error::") + msg)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as fh:
            fh.write("### CI status on master\n\n")
            fh.write("".join(f"- {l}\n" for l in lines) + "\n")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
