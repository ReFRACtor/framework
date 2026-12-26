#!/usr/bin/env python3
"""F0 step 4a (claude_notes/modernization_plan.md): time the Release builds of
configure_builds.sh against each other, round robin.

  measure.py run <out.jsonl> [--rounds N] [--builds base,assert,...] [--workloads unit,timing,fixtures]
  measure.py summary <out.jsonl>

Each round runs, for each build in turn (the order rotates every round, so no
build always goes first), three workloads, and appends one JSON line per
workload to <out.jsonl>: round, build, workload, wall seconds, exit status,
the load average before it started, and for the fixtures the largest relative
difference from the C++14 numerical baseline.

  unit      every C++ unit suite, serially (ctest -R ^unit/ -j 1)
  timing    the timing test cases (L2_FP_TIMING_CHECK) but fluorescence_effect's,
            which fails (bug 5)
  fixtures  forward model radiances and Jacobians of two configuration
            fixtures (script/numerical_baseline.py compare against
            ../framework-build/numerical_baseline/release-cxx14, with the
            environment's ABSCO tables, as it was recorded), so the results are checked the same in every run

Run it on an idle machine and nothing else heavy beside it. "summary" prints
the median and spread of each workload per build, and the median's change
from base. A run can be stopped and continued: "run" starts after the last
round in <out.jsonl>.
"""
import argparse
import json
import os
import re
import statistics
import subprocess
import sys
import time

SRC = os.path.realpath(os.path.join(os.path.dirname(__file__), "../.."))
AREA = os.path.realpath(
    subprocess.run([os.path.join(SRC, "script/build_area.sh")], capture_output=True, text=True, check=True).stdout.strip()
)
BASELINE = os.path.join(AREA, "numerical_baseline/release-cxx14")
FIXTURES = ["lambertian_example_config", "coxmunk_example_config"]
TIMING_TESTS = ("ils_instrument_timing/timing:atmosphere_standard_jac/optical_depth_timing:"
                "absco_hdf/timing:l_rad_rt_lambertian/l_rad_timing")


def pixi():
    for d in os.environ.get("PATH", "").split(":"):
        if os.access(os.path.join(d, "pixi"), os.X_OK):
            return os.path.join(d, "pixi")
    return os.path.expanduser("~/.pixi/bin/pixi")


def ctest_exports(build):
    """srcdir, abscodir and LUA_PATH as the build's ctest_wrap.sh sets them."""
    out = []
    with open(os.path.join(build, "test/ctest_wrap.sh")) as f:
        for line in f:
            if re.match(r"export (srcdir|abscodir|LUA_PATH)=", line):
                out.append(line.strip())
    return "; ".join(out)


def command(name, workload):
    build = os.path.join(AREA, f"build-release-{name}")
    if workload == "unit":
        return build, f"cd {build}/test && bash ctest_wrap.sh -R '^unit/' -j 1"
    if workload == "timing":
        return build, (f"{ctest_exports(build)}; export L2_FP_TIMING_CHECK=1; cd {build}/test && "
                       f"./test_all --run_test={TIMING_TESTS}")
    only = " ".join(f"--only {f}" for f in FIXTURES)
    return build, (f"source $CONDA_PREFIX/setup_fp_env.sh; export abs_top_srcdir={SRC}; cd {AREA}; "
                   f"python {SRC}/script/numerical_baseline.py compare {BASELINE} {only}")


def run_one(name, workload, logdir):
    _, cmd = command(name, workload)
    env_dir = os.path.join(AREA, f"pixi-env-release-{name}")
    p = pixi()
    full = ["env", "-i", f"HOME={os.environ['HOME']}", f"USER={os.environ.get('USER', '')}",
            "TERM=dumb", f"PATH={os.path.dirname(p)}:/usr/bin:/bin",
            p, "run", "--manifest-path", env_dir, "bash", "-c", cmd]
    load = os.getloadavg()[0]
    log = os.path.join(logdir, f"{name}-{workload}.log")
    t = time.monotonic()
    with open(log, "w") as f:
        rc = subprocess.call(full, stdout=f, stderr=subprocess.STDOUT)
    wall = time.monotonic() - t
    rec = {"build": name, "workload": workload, "seconds": round(wall, 2), "rc": rc,
           "load_before": round(load, 2)}
    if workload == "fixtures":
        with open(log) as f:
            m = re.search(r"largest relative difference over all: (\S+)", f.read())
        rec["max_rel_diff"] = float(m.group(1)) if m else None
    return rec


def run(a):
    builds = a.builds.split(",")
    workloads = a.workloads.split(",")
    done = 0
    if os.path.exists(a.out):
        with open(a.out) as f:
            done = max((json.loads(l)["round"] for l in f if l.strip()), default=0)
    logdir = os.path.splitext(a.out)[0] + "-logs"
    os.makedirs(logdir, exist_ok=True)
    for r in range(done + 1, a.rounds + 1):
        k = (r - 1) % len(builds)
        for name in builds[k:] + builds[:k]:
            for w in workloads:
                rec = run_one(name, w, logdir)
                rec["round"] = r
                with open(a.out, "a") as f:
                    f.write(json.dumps(rec) + "\n")
                print(json.dumps(rec), flush=True)
    return 0


def summary(a):
    with open(a.out) as f:
        recs = [json.loads(l) for l in f if l.strip()]
    builds = list(dict.fromkeys(r["build"] for r in recs))
    workloads = list(dict.fromkeys(r["workload"] for r in recs))
    status = 0
    for w in workloads:
        print(f"{w}:")
        base = None
        for b in builds:
            s = [r["seconds"] for r in recs if r["build"] == b and r["workload"] == w]
            bad = [r for r in recs if r["build"] == b and r["workload"] == w and r["rc"] != 0]
            if not s:
                continue
            med = statistics.median(s)
            sd = statistics.stdev(s) if len(s) > 1 else 0.0
            if b == "base":
                base = med
            rel = f"{100 * (med / base - 1):+6.2f}%" if base else "      "
            note = f"  {len(bad)} runs FAILED" if bad else ""
            if w == "fixtures":
                diffs = {r.get("max_rel_diff") for r in recs if r["build"] == b and r["workload"] == w}
                note += f"  max rel diff {sorted(diffs, key=str)}"
            print(f"  {b:10s} n={len(s):2d} median {med:9.2f} s  sd {sd:7.2f} s ({100 * sd / med:4.1f}%)  {rel}{note}")
            status |= bool(bad)
    loads = [r["load_before"] for r in recs]
    print(f"load average before a workload: median {statistics.median(loads):.2f}, max {max(loads):.2f}")
    return 1 if status else 0


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("action", choices=["run", "summary"])
    p.add_argument("out")
    p.add_argument("--rounds", type=int, default=5)
    p.add_argument("--builds", default="base,assert,hardened,hardrest")
    p.add_argument("--workloads", default="unit,timing,fixtures")
    a = p.parse_args()
    return run(a) if a.action == "run" else summary(a)


if __name__ == "__main__":
    sys.exit(main())
