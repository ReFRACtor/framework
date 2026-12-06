"""Merge per-suite Boost JUnit files (one test_all run per suite) into one
file, keeping only the test cases of the suite each file was run for (Boost
lists every other test unit as skipped).

    merge_boost_junit.py [--logs DIR] JUNIT_DIR OUT.xml

A test case skipped with REFRACTOR_SKIP_UNLESS prints
"SKIPPED: <suite>/<case>: <reason>" and Boost's JUnit calls it passed; the
suite's log (DIR/<suite>.log, written by test/run_suite.sh; DIR defaults to
JUNIT_DIR/../log) is read for those lines and the case is marked skipped
with its reason."""
import argparse
import pathlib
import re
import xml.etree.ElementTree as ET

SKIP_RE = re.compile(r"SKIPPED: (\S+): (.*)$")


def skipped_cases(log: pathlib.Path) -> dict[str, str]:
    res: dict[str, str] = {}
    if log.exists():
        for line in log.read_text(errors="replace").splitlines():
            m = SKIP_RE.search(line)
            if m:
                res[m.group(1)] = m.group(2)
    return res


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("junit_dir", type=pathlib.Path)
    parser.add_argument("out")
    parser.add_argument("--logs", type=pathlib.Path)
    args = parser.parse_args()
    logs = args.logs or args.junit_dir.parent / "log"
    out = ET.Element("testsuite", name="unit")
    nskip = 0
    for f in sorted(args.junit_dir.glob("*.xml")):
        suite = f.stem
        skipped = skipped_cases(logs / f"{suite}.log")
        for tc in ET.parse(f).getroot().iter("testcase"):
            c = tc.get("classname") or ""
            if not (c == suite or c.startswith(suite + "/") or c.startswith(suite + ".")):
                continue
            name = f"{c.replace('.', '/')}/{tc.get('name')}"
            reason = skipped.get(name)
            if reason is not None and tc.find("failure") is None and tc.find("error") is None:
                for child in list(tc):
                    if child.tag == "skipped":
                        tc.remove(child)
                s = ET.Element("skipped", message=reason)
                tc.insert(0, s)
                nskip += 1
            out.append(tc)
    ET.ElementTree(out).write(args.out)
    print(args.out, len(out), "test cases,", nskip, "skipped with REFRACTOR_SKIP_UNLESS")


if __name__ == "__main__":
    main()
