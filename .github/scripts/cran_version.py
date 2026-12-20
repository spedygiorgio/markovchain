#!/usr/bin/env python3
"""Version step of cran-release.yaml.

Decides the version of the tarball from the version in DESCRIPTION, the one
published on CRAN and the requested bump, then rewrites DESCRIPTION and the
top heading of NEWS.md in the working copy when the version changes.

bump:
  auto   keep DESCRIPTION's version if it is newer than CRAN's (after dropping
         a development suffix such as .9000), otherwise bump CRAN's patch;
  none   keep DESCRIPTION's version; fail if CRAN already has it;
  patch | minor | major
         bump DESCRIPTION's version (without development suffix).
In every case the result must be newer than CRAN's version.

Usage: cran_version.py <bump> [<pkg dir>]
The CRAN version is read from the CRAN_VERSION environment variable when set
("" = not on CRAN), otherwise from PACKAGES on cloud.r-project.org.
Writes package, desc_version, cran_version, version and bumped to $GITHUB_OUTPUT.
"""

import os
import re
import sys
import urllib.request

CRAN_PACKAGES = "https://cloud.r-project.org/src/contrib/PACKAGES"


def parse(v):
    return tuple(int(x) for x in re.split(r"[.-]", v.strip()))


def fmt(t):
    return ".".join(str(x) for x in t)


def release_part(t):
    """Drop a development suffix: 1.6.4.9000 -> 1.6.4."""
    if len(t) > 3 and t[3] >= 9000:
        return t[:3]
    return t


def bump(t, what):
    t = list(t[:3]) + [0] * (3 - len(t[:3]))
    if what == "major":
        return (t[0] + 1, 0, 0)
    if what == "minor":
        return (t[0], t[1] + 1, 0)
    return (t[0], t[1], t[2] + 1)


def cran_version(PKG):
    if "CRAN_VERSION" in os.environ:
        v = os.environ["CRAN_VERSION"].strip()
        return parse(v) if v else None
    with urllib.request.urlopen(CRAN_PACKAGES, timeout=60) as resp:
        text = resp.read().decode("utf-8", "replace")
    for block in text.split("\n\n"):
        if re.search(rf"^Package:\s*{PKG}\s*$", block, re.M):
            return parse(re.search(r"^Version:\s*(\S+)", block, re.M).group(1))
    return None


def decide(desc, cran, mode):
    base = release_part(desc)
    if mode == "auto":
        target = base if cran is None or base > cran else bump(cran, "patch")
    elif mode == "none":
        target = desc
    elif mode in ("patch", "minor", "major"):
        target = bump(base, mode)
    else:
        raise SystemExit(f"::error::unknown bump '{mode}'")
    if cran is not None and target <= cran:
        raise SystemExit(f"::error::version {fmt(target)} is not newer than the "
                         f"CRAN version {fmt(cran)}; choose a bump")
    return target


def update_news(path, old, new, cran, pkg):
    """Make the top heading of NEWS.md name the new version."""
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    note = _news_lines(lines, new, cran, pkg)
    if note:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines))
    return note


def _news_lines(lines, new, cran, PKG):
    """Edit the lines of NEWS.md in place; return a note or None."""
    idx = next((i for i, l in enumerate(lines)
                if re.match(rf"#\s+{PKG}\b", l)), None)
    heading = f"# {PKG} {new}"
    if idx is None:
        lines[0:0] = [heading, "", "* Maintenance release.", ""]
        return "NEWS.md had no version heading: added one."
    m = re.match(rf"#\s+{PKG}\s+(.*?)\s*$", lines[idx])
    top = m.group(1) if m else ""
    try:
        top_v = parse(top)
    except ValueError:
        top_v = None  # e.g. "(development version)"
    if top_v == parse(new):
        return None
    if top_v is not None and cran is not None and top_v <= cran:
        # the top section is already on CRAN: open a new one
        lines[idx:idx] = [heading, "", "* Maintenance release.", ""]
        return (f"NEWS.md had no section for {new}: added a placeholder entry, "
                "replace it with the real changes in the bump PR.")
    lines[idx] = heading
    return f"NEWS.md: heading '{top}' renamed to {new}."


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "auto"
    pkg_dir = sys.argv[2] if len(sys.argv) > 2 else "."
    desc_path = os.path.join(pkg_dir, "DESCRIPTION")
    with open(desc_path, encoding="utf-8") as fh:
        desc_text = fh.read()
    desc_str = re.search(r"^Version:\s*(\S+)", desc_text, re.M).group(1)
    desc = parse(desc_str)
    pkg = re.search(r"^Package:\s*(\S+)", desc_text, re.M).group(1)
    cran = cran_version(pkg)
    target = fmt(decide(desc, cran, mode))
    bumped = target != desc_str

    notes = []
    if bumped:
        desc_text = re.sub(r"^Version:.*$", f"Version: {target}", desc_text,
                           count=1, flags=re.M)
        with open(desc_path, "w", encoding="utf-8") as fh:
            fh.write(desc_text)
        notes.append(f"DESCRIPTION: version {desc_str} -> {target}.")
    news_path = os.path.join(pkg_dir, "NEWS.md")
    if os.path.exists(news_path):
        note = update_news(news_path, desc_str, target, cran, pkg)
        if note:
            notes.append(note)
            bumped = True  # NEWS.md changed too: it goes in the bump PR

    cran_str = fmt(cran) if cran else "not on CRAN"
    print(f"DESCRIPTION {desc_str}, CRAN {cran_str}, bump '{mode}' -> {target}")
    for n in notes:
        print(("::warning::" if "placeholder" in n else "") + n)

    out = os.environ.get("GITHUB_OUTPUT")
    if out:
        with open(out, "a") as fh:
            fh.write(f"package={pkg}\ndesc_version={desc_str}\ncran_version={cran_str}\n"
                     f"version={target}\nbumped={'true' if bumped else 'false'}\n")
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as fh:
            fh.write("### Version\n\n"
                     f"| DESCRIPTION | CRAN | bump | tarball |\n|---|---|---|---|\n"
                     f"| {desc_str} | {cran_str} | {mode} | **{target}** |\n\n")
            fh.write("".join(f"- {n}\n" for n in notes) + "\n")


if __name__ == "__main__":
    main()
