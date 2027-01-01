"""Compare two runs of typed_probe.py: typed_compare.py DEBUG_OUT RELEASE_OUT

  CRASH     calls that end the process in either build
  UNCHECKED calls that only the Debug build refuses (an exception, or an
            abort by libstdc++'s or Blitz's check) while Release goes on:
            there, a wrong memory access or a wrong result
One line per function: how many calls, and the first.
"""

import collections
import sys


def read(d):
    with open(d + "/calls.txt") as fh:
        return {tuple(x[:2]): x[2] for x in (ln.rstrip("\n").split("\t", 2) for ln in fh) if len(x) == 3}


a, b = read(sys.argv[1]), read(sys.argv[2])
bad = ("CRASH", "EXIT", "SLOW")
crash, unchecked = collections.defaultdict(list), collections.defaultdict(list)
for k in {**a, **b}:
    x, y = a.get(k, "-"), b.get(k, "-")
    if x.startswith(bad) or y.startswith(bad):
        crash[k[0]].append((k[1], x, y))
    elif x.startswith("exc") and y == "ok":
        unchecked[k[0]].append((k[1], x, y))
for title, d in (("CRASH", crash), ("UNCHECKED", unchecked)):
    print(f"== {title}: {len(d)} functions, {sum(map(len, d.values()))} calls")
    for f, v in sorted(d.items()):
        k, x, y = v[0]
        print(f"{f} ({len(v)}): {k[:90]} | Debug {x[:110]} | Release {y[:40]}")
