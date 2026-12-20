#!/usr/bin/env python3
"""Reads an R CMD check log (00check.log) for cran-release.yaml.

Fails on any ERROR or WARNING. NOTEs are listed; with --strict a NOTE fails
too, unless all its lines are among the expected ones (CRAN incoming
feasibility: maintainer, days since last update, updates in the last months)
or the whole entry is one of EXPECTED_ENTRIES.

Writes a one-line result (for cran-comments.md) to --result FILE and the
details to $GITHUB_STEP_SUMMARY.

Usage: cran_check_log.py <00check.log> <label> [--strict] [--result FILE]
"""

import os
import re
import sys

EXPECTED = [
    r"^Maintainer: ",
    r"^Days since last update: ",
    r"^Number of updates in past 6 months: ",
    r"^New submission",
]

# Whole check entries that are expected for markovchain, matched against the
# full text of the entry. Same list as `accepted` in check-cran-notes.R (used
# by R-CMD-check.yaml): these NOTEs are explained in cran-comments.md.
EXPECTED_ENTRIES = [
    # compiled code (Rcpp, RcppArmadillo, RcppParallel) makes libs/ large
    r"checking installed package size",
    # src/Makevars uses $(shell ...): GNU make is in SystemRequirements
    r"GNU make is a SystemRequirements",
    # R CMD check cannot reach the time server from some runners
    r"unable to verify current time",
]


def blocks(log):
    """[(severity, text)] for each check whose result is NOTE/WARNING/ERROR."""
    out = []
    cur = None
    for line in log.splitlines():
        if line.startswith("* "):
            if cur:
                out.append(cur)
                cur = None
            m = re.search(r"\.\.\. (?:\[.*?\] )?(NOTE|WARNING|ERROR)\s*$", line)
            if m:
                cur = [m.group(1), [line]]
            elif re.search(r"(ERROR|WARNING)\s*$", line) and "..." not in line:
                cur = ["ERROR" if line.rstrip().endswith("ERROR") else "WARNING", [line]]
        elif line.startswith("Status:"):
            if cur:
                out.append(cur)
                cur = None
        elif cur:
            cur[1].append(line)
    if cur:
        out.append(cur)
    return [(s, "\n".join(t).rstrip()) for s, t in out]


def unexpected_note(text):
    if any(re.search(p, text) for p in EXPECTED_ENTRIES):
        return False
    body = [l.strip() for l in text.splitlines()[1:]]
    body = [l for l in body if l and not any(re.match(p, l) for p in EXPECTED)]
    return bool(body)


def main():
    args = sys.argv[1:]
    strict = "--strict" in args
    result_file = None
    if "--result" in args:
        result_file = args[args.index("--result") + 1]
    path, label = args[0], args[1]
    with open(path, encoding="utf-8", errors="replace") as fh:
        log = fh.read()
    found = blocks(log)
    status = re.search(r"^Status: (.*)$", log, re.M)
    n = {s: sum(1 for x, _ in found if x == s) for s in ("ERROR", "WARNING", "NOTE")}
    if status is None and n["ERROR"] == 0:
        n["ERROR"] = 1  # the check stopped before the end
    failed = n["ERROR"] > 0 or n["WARNING"] > 0
    bad_notes = [t for s, t in found if s == "NOTE" and unexpected_note(t)]
    if strict and bad_notes:
        failed = True

    line = (f"{label}: {n['ERROR']} errors | {n['WARNING']} warnings | "
            f"{n['NOTE']} notes")
    print(line)
    for s, t in found:
        print(f"::{'error' if s != 'NOTE' else 'warning'}::{label}: {t.splitlines()[0]}")
        print(t)
    if result_file:
        with open(result_file, "w") as fh:
            fh.write(line + "\n")
            for s, t in found:
                fh.write(f"\n{s}:\n{t}\n")
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as fh:
            fh.write(f"### R CMD check --as-cran ({label})\n\n"
                     f"{'❌' if failed else '✅'} {line}\n\n")
            for s, t in found:
                fh.write(f"<details><summary>{s}: {t.splitlines()[0]}</summary>\n\n"
                         f"```\n{t}\n```\n</details>\n\n")
    if failed:
        why = "unexpected NOTEs (strict mode)" if not (n["ERROR"] or n["WARNING"]) else "errors or warnings"
        print(f"::error::{label}: R CMD check found {why}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
