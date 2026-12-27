#!/usr/bin/env python3
"""List every Creator subclass of refractor.framework.factory.creator, by
module, with whether framework's configurations (test/unit/config/*.py) or
Python tests (python/tests/*.py) use it, and whether a creator test
(python/tests/factory_creator_<module>_test.py) names it.

Run with the environment's python (the package is the installed one):
    python script/list_creators.py [--summary]

Origin: plan FT5 (the count of creators and which have a test).
"""
import inspect
import os
import re
import sys

from refractor.framework.factory import creator as creator_pkg
from refractor.framework.factory.creator.base import Creator

TOP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The 9 MUSES and GMAO creators, deleted in F1 step 2b (DR8): no test.
DELETED_MODULES = ("muses", "gmao")


def read_all(pattern_dir, suffix=".py"):
    text = ""
    for fname in sorted(os.listdir(pattern_dir)):
        if fname.endswith(suffix):
            with open(os.path.join(pattern_dir, fname)) as fh:
                text += fh.read() + "\n"
    return text


def creators():
    """(module name, class name) for every Creator subclass defined in a
    module of the creator package, in module then name order."""
    found = []
    for mname in sorted(dir(creator_pkg)):
        mod = getattr(creator_pkg, mname)
        if not inspect.ismodule(mod) or not mod.__name__.startswith(
                creator_pkg.__name__ + "."):
            continue
        for cname, cls in sorted(vars(mod).items()):
            if (inspect.isclass(cls) and issubclass(cls, Creator)
                    and cls.__module__ == mod.__name__):
                found.append((mname, cname))
    return found


def main():
    config_text = read_all(os.path.join(TOP, "test/unit/config"))
    test_dir = os.path.join(TOP, "python/tests")
    test_text = ""
    creator_test_text = {}
    for fname in sorted(os.listdir(test_dir)):
        if not fname.endswith(".py"):
            continue
        with open(os.path.join(test_dir, fname)) as fh:
            t = fh.read()
        m = re.match(r"factory_creator_(\w+)_test\.py$", fname)
        if m:
            creator_test_text[m.group(1)] = t
        else:
            test_text += t + "\n"
    rows = []
    for mname, cname in creators():
        pat = re.compile(r"\b(?:%s\.)?%s\b" % (mname, cname))
        in_cfg = bool(re.search(r"\b%s\.%s\b" % (mname, cname), config_text))
        in_test = bool(re.search(r"\b%s\.%s\b" % (mname, cname), test_text))
        tested = bool(re.search(r"\b%s\b" % cname,
                                creator_test_text.get(mname, "")))
        rows.append((mname, cname, in_cfg, in_test, tested))
    if "--summary" not in sys.argv:
        print("%-12s %-40s %-6s %-6s %s" % ("module", "creator", "config",
                                            "tests", "creator test"))
        for mname, cname, c, t, ct in rows:
            note = ("deleted (F1 2b)" if mname in DELETED_MODULES else
                    "yes" if ct else "NO")
            print("%-12s %-40s %-6s %-6s %s" % (mname, cname,
                                                "yes" if c else "-",
                                                "yes" if t else "-", note))
    live = [r for r in rows if r[0] not in DELETED_MODULES]
    print("total %d; deleted (muses, gmao) %d; to test %d; "
          "used by a configuration %d; used by a test %d; named in a "
          "creator test %d; without a creator test %d" %
          (len(rows), len(rows) - len(live), len(live),
           sum(r[2] for r in live), sum(r[3] for r in live),
           sum(r[4] for r in live), sum(not r[4] for r in live)))


if __name__ == "__main__":
    main()
