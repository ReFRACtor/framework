"""Merge per-suite Boost JUnit files (one test_all run per suite) into one
file, keeping only the test cases of the suite each file was run for (Boost
lists every other test unit as skipped)."""
import sys, pathlib, xml.etree.ElementTree as ET
out = ET.Element("testsuite", name="unit")
for f in sorted(pathlib.Path(sys.argv[1]).glob("*.xml")):
    suite = f.stem
    for tc in ET.parse(f).getroot().iter("testcase"):
        c = tc.get("classname") or ""
        if c == suite or c.startswith(suite + "/") or c.startswith(suite + "."):
            out.append(tc)
ET.ElementTree(out).write(sys.argv[2])
print(sys.argv[2], len(out))
