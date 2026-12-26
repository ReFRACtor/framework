#! /usr/bin/env python
"""Summarize the output of script/coverage.sh.

Usage: coverage_summary.py <source dir> <coverage output dir>

Writes summary.md (the tables) and uncovered/, one file per hand-written C++
source file with the line ranges the C++ tests don't run.

Line coverage counts distinct executable lines: gcovr counts a line once per
template instantiation, so a line is covered here if any instantiation ran.
"""

from __future__ import annotations

import json
import os
import re
import sys
from collections import defaultdict

AREAS = [
    "lib/Interface",
    "lib/Implementation",
    "lib/RadiativeTransfer",
    "lib/StateMapping",
    "lib/Support",
    "lib/Lua",
    "lib/Example",
    "lib/Heritage",
]

# The files made by the RT interface generator (plan section 6.6): LIDORT,
# VLIDORT (with the common Spurr classes), 2stream and first order, the C++,
# the Fortran and their serialization and io files. Their _test.cc are tests
# and are already excluded.
GENERATED_RE = re.compile(
    r"^lib/RadiativeTransfer/(lidort|vlidort|spurr|twostream|first_order)_interface(_|\.)"
)
FORTRAN_RE = re.compile(r"\.(f|f90|f95)$", re.IGNORECASE)

Cov = dict[str, dict[int, bool]]


def line_coverage(fname: str) -> Cov:
    """Map file -> {line: covered} from a gcovr JSON file."""
    res: Cov = defaultdict(dict)
    with open(fname) as fh:
        d = json.load(fh)
    for f in d["files"]:
        # Files outside the source tree (compiler and library headers).
        if f["file"].startswith("/"):
            continue
        lines = res[f["file"]]
        for ln in f["lines"]:
            if ln.get("gcovr/noncode"):
                continue
            n = ln["line_number"]
            lines[n] = lines.get(n, False) or ln["count"] > 0
    return res


def merge(a: Cov, b: Cov) -> Cov:
    res: Cov = defaultdict(dict)
    for cov in (a, b):
        for f, lines in cov.items():
            for n, c in lines.items():
                res[f][n] = res[f].get(n, False) or c
    return res


def kind(f: str) -> str:
    """cpp (hand-written C++), generated, fortran or other."""
    if not f.startswith("lib/"):
        return "other"
    if GENERATED_RE.match(f):
        return "generated"
    if FORTRAN_RE.search(f):
        return "fortran"
    return "cpp"


def area(f: str) -> str:
    for a in AREAS:
        if f.startswith(a + "/"):
            return a
    return "other"


def totals(cov: Cov) -> tuple[int, int]:
    n = sum(len(v) for v in cov.values())
    c = sum(sum(v.values()) for v in cov.values())
    return c, n


def pct(c: int, n: int) -> str:
    return f"{100.0 * c / n:.1f}%" if n else "-"


def ranges(lines: list[int]) -> str:
    """Compress sorted line numbers into "a-b, c, ..."."""
    res = []
    start = prev = None
    for n in lines:
        if start is None:
            start = prev = n
        elif n == prev + 1:
            prev = n
        else:
            res.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = prev = n
    if start is not None:
        res.append(f"{start}-{prev}" if start != prev else f"{start}")
    return ", ".join(res)


def table_row(label: str, files: list[str], cpp: Cov, both: Cov) -> str:
    ca, n = totals({f: cpp.get(f, {k: False for k in both[f]}) for f in files})
    cb, _ = totals({f: both[f] for f in files})
    zero = sum(1 for f in files if not any(cpp.get(f, {}).values()))
    return (
        f"| {label} | {len(files)} | {zero} | {n:,} | {pct(ca, n)} | {pct(cb, n)} |"
    )


def swig_summary(fname: str) -> list[str]:
    """One line for the SWIG wrapper (generated *PYTHON_wrap.cxx), run by the
    python tests."""
    with open(fname) as fh:
        d = json.load(fh)
    c = n = nf = 0
    for f in d["files"]:
        if not f["file"].endswith(".cxx"):
            continue
        nf += 1
        for ln in f["lines"]:
            if ln.get("gcovr/noncode"):
                continue
            n += 1
            c += ln["count"] > 0
    return [
        f"| SWIG wrapper (`bindings/python/swig/*_wrap.cxx`, python tests) | {nf} | "
        f"{n:,} | {pct(c, n)} |"
    ]


def python_summary(fname: str) -> list[str]:
    with open(fname) as fh:
        d = json.load(fh)
    sub: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0])
    for f, v in d["files"].items():
        # .../refractor/framework/<subpackage>/x.py or .../framework/x.py
        rel = f.split("refractor/framework/", 1)[-1]
        parts = rel.split("/")
        s = "/".join(parts[:2]) if rel.startswith("factory/creator/") else parts[0]
        if len(parts) == 1:
            s = "(top level modules)"
        t = v["summary"]
        sub[s][0] += 1
        sub[s][1] += t["num_statements"]
        sub[s][2] += t["covered_lines"]
    t = d["totals"]
    out = [
        "## Python package `refractor.framework` (python tests)",
        "",
        (
            f"{t['percent_covered']:.1f}% ({t['covered_lines']:,} of "
            f"{t['num_statements']:,} statements), {len(d['files'])} files. "
            "The SWIG-generated `refractor.framework_swig` is not included."
        ),
        "",
        "| Subpackage | Files | Statements | Covered |",
        "|---|---|---|---|",
    ]
    for s, (nf, n, c) in sorted(sub.items()):
        out.append(f"| `{s}` | {nf} | {n:,} | {pct(c, n)} |")
    out += [
        "",
        "Files with the most statements not run:",
        "",
        "| Missed / statements | Covered | Module |",
        "|---|---|---|",
    ]
    mods = []
    for f, v in d["files"].items():
        s = v["summary"]
        mods.append((s["missing_lines"], s["num_statements"], s["percent_covered"], f))
    mods.sort(reverse=True)
    for m, n, p, f in mods[:15]:
        out.append(
            f"| {m} / {n} | {p:.0f}% | `{f.split('refractor/framework/', 1)[-1]}` |"
        )
    out.append("")
    return out


def main() -> None:
    srcdir, outdir = sys.argv[1:3]
    out: list[str] = ["# Coverage summary", ""]
    cpp_f = os.path.join(outdir, "cpp_only.json")
    py_f = os.path.join(outdir, "py_cpp.json")
    cpp_all = line_coverage(cpp_f) if os.path.exists(cpp_f) else {}
    pyc_all = line_coverage(py_f) if os.path.exists(py_f) else {}
    both_all = merge(cpp_all, pyc_all)

    if both_all:
        groups: dict[str, list[str]] = defaultdict(list)
        for f in both_all:
            groups[kind(f)].append(f)
        hand = groups["cpp"]
        cpp, both = cpp_all, both_all
        out += [
            "## Hand-written C++ in `lib/` by directory (distinct executable lines)",
            "",
            "Files at 0%: no line run by the C++ tests alone. "
            "Excluded: tests, fixtures, the generated RT interface, lib's Fortran.",
            "",
            "| Directory | Files | Files at 0% | Lines | C++ tests alone | C++ + python |",
            "|---|---|---|---|---|---|",
        ]
        by_area: dict[str, list[str]] = defaultdict(list)
        for f in hand:
            by_area[area(f)].append(f)
        for a in AREAS + ["other"]:
            if by_area.get(a):
                out.append(table_row(f"`{a}`", by_area[a], cpp, both))
        out += [table_row("**Total**", hand, cpp, both).replace("| **Total**", "| **Total**"), ""]

        out += [
            "## Separate lines (not in the table above)",
            "",
            "| Part | Files | Files at 0% | Lines | C++ tests alone | C++ + python |",
            "|---|---|---|---|---|---|",
        ]
        out.append(
            table_row(
                "Generated RT interface (LIDORT, VLIDORT, Spurr, 2stream, first order)",
                groups["generated"],
                cpp,
                both,
            )
        )
        out.append(table_row("`lib/` Fortran, not generated", groups["fortran"], cpp, both))
        if groups["other"]:
            out.append(table_row("Other files", groups["other"], cpp, both))
        b_json = os.path.join(outdir, "bindings.json")
        out += [""]
        if os.path.exists(b_json):
            out += [
                "| Part | Files | Lines | Run by python tests |",
                "|---|---|---|---|",
            ] + swig_summary(b_json) + [""]

        # Lines by how well their file is covered, C++ tests alone.
        buckets = {"0%": 0, "<50%": 0, "50-80%": 0, ">=80%": 0}
        rows = []
        for f in hand:
            lines = cpp.get(f, {k: False for k in both[f]})
            c, n = sum(lines.values()), len(lines)
            p = c / n if n else 1
            key = (
                "0%" if c == 0 else "<50%" if p < 0.5 else "50-80%" if p < 0.8 else ">=80%"
            )
            buckets[key] += n
            rows.append((n - c, n, p, f))
        out += [
            "Hand-written lines by file coverage (C++ tests alone): "
            + ", ".join(f"{v:,} in files at {k}" for k, v in buckets.items()),
            "",
            "## The 30 largest hand-written C++ gaps (C++ tests alone)",
            "",
            "| Uncovered / lines | Covered | C++ + python | File |",
            "|---|---|---|---|",
        ]
        rows.sort(reverse=True)
        for u, n, p, f in rows[:30]:
            out.append(
                f"| {u} / {n} | {100 * p:.0f}% | "
                f"{100 * sum(both[f].values()) / n:.0f}% | `{f}` |"
            )
        out += [
            "",
            "Files at 0% (C++ tests alone): "
            + ", ".join(f"`{f}`" for u, n, p, f in rows if p == 0 and n),
            "",
        ]

        # Per file uncovered lines, for writing tests.
        udir = os.path.join(outdir, "uncovered")
        os.makedirs(udir, exist_ok=True)
        for fn in os.listdir(udir):
            os.remove(os.path.join(udir, fn))
        for u, n, p, f in rows:
            if u == 0:
                continue
            lines = cpp.get(f, {k: False for k in both[f]})
            miss = sorted(k for k, v in lines.items() if not v)
            miss_both = sorted(k for k, v in both[f].items() if not v)
            with open(os.path.join(udir, f.replace("/", "__") + ".txt"), "w") as fh:
                print(f"{f}: {u} of {n} lines not run by the C++ tests", file=fh)
                print(f"Not run by C++ tests: {ranges(miss)}", file=fh)
                print(f"Not run by C++ or python tests: {ranges(miss_both)}", file=fh)

    py_json = os.path.join(outdir, "py.json")
    if os.path.exists(py_json):
        out += python_summary(py_json)

    with open(os.path.join(outdir, "summary.md"), "w") as fh:
        fh.write("\n".join(out))


if __name__ == "__main__":
    main()
