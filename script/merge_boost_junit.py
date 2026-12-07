"""Merge per-suite Boost JUnit files (one test_all run per suite) into one
file, keeping only the test cases of the suite each file was run for (Boost
lists every other test unit as skipped).

    merge_boost_junit.py [--logs DIR] [--ctest CTEST] JUNIT_DIR OUT.xml

The suites are those of the test list (ctest -N -R ^unit/ run in JUNIT_DIR's
parent, the build's test/ directory, as script/test_suites.py does), not the
files found, so the file of a suite that no longer exists is not counted.
A suite of the list with a log but no JUnit file (the process died or
exited early) or with neither (not run) gets one error test case.

A test case skipped with REFRACTOR_SKIP_UNLESS prints
"SKIPPED: <suite>/<case>: <reason>" and Boost's JUnit calls it passed; the
suite's log (DIR/<suite>.log, written by test/run_suite.sh; DIR defaults to
JUNIT_DIR/../log) is read for those lines and the case is marked skipped
with its reason."""
import argparse
import pathlib
import re
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from test_suites import suites  # noqa: E402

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
    parser.add_argument("--ctest", default="ctest")
    args = parser.parse_args()
    logs = args.logs or args.junit_dir.parent / "log"
    out = ET.Element("testsuite", name="unit")
    nskip = 0
    nerr = 0
    for suite in suites(args.junit_dir.resolve().parent, args.ctest):
        f = args.junit_dir / f"{suite}.xml"
        log = logs / f"{suite}.log"
        root = None
        if f.exists():
            try:
                root = ET.parse(f).getroot()
            except ET.ParseError:
                # test_all ended while writing it (a sanitizer abort, say)
                root = None
        if root is None:
            if f.exists():
                tail = "\n".join(log.read_text(errors="replace").splitlines()[-15:]) if log.exists() else ""
                msg = f"JUnit file for {suite} is incomplete: test_all ended while writing it (crashed or aborted)"
            elif log.exists():
                tail = "\n".join(log.read_text(errors="replace").splitlines()[-15:])
                msg = f"no JUnit file for {suite}: test_all ended before writing it (crashed or exited early)"
            else:
                tail = ""
                msg = f"no JUnit file and no log for {suite}: the suite did not run"
            tc = ET.SubElement(out, "testcase", classname=suite, name="(suite did not finish)")
            ET.SubElement(tc, "error", message=msg).text = tail
            nerr += 1
            continue
        skipped = skipped_cases(log)
        for tc in root.iter("testcase"):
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
    print(args.out, len(out), "test cases,", nskip, "skipped with REFRACTOR_SKIP_UNLESS,",
          nerr, "suites without a JUnit file")
    if nerr:
        print("merge_boost_junit.py: error test cases written for suites that did not finish")


if __name__ == "__main__":
    main()
