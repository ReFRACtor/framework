#!/usr/bin/env python3
"""Record or compare framework's timing baseline (plan F0 step 8).

    timing_baseline.py record <out.json> [--build DIR] [--env DIR] [--runs N]
    timing_baseline.py compare <baseline.json> <out.json> [--threshold PCT]

"record" runs each workload N times (default 5) in turn, in the given
Release build directory and its pixi environment (default
../framework-build/build-release and pixi-env-release), and writes the best
(smallest) wall time of each, with all the times and the load average, to
<out.json>. The workloads:

  cxx:<suite>/<case>  each C++ timing case (L2_FP_TIMING_CHECK) but
                      fluorescence_effect/timing (bug 5), a test_all process
                      each, so the time includes starting it and its fixture
  python_fm           the lambertian configuration fixture's forward model,
                      radiance and Jacobian of every channel, from Python:
                      the same work as cxx:standard_forward_model_timing/timing
                      (the time from before read_shelve, import left out)
  python_calls        a loop of cheap calls through the bindings (property
                      reads, a small object made and converted, a small array
                      returned), for the cost of a call

"compare" prints each workload's best time against the baseline and exits 1
if any is slower by more than the threshold (default 5%). A slowdown is then
reported with its cause (the plan: shared_ptr, stack traces, the nanobind
casters and the checked Fortran views can each move these), not hidden.

Run it on an idle machine (the load is recorded) with nothing else heavy
beside it, after "ninja install" in the build.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

SRC = os.path.realpath(os.path.join(os.path.dirname(__file__), ".."))
AREA = os.path.realpath(
    subprocess.run([os.path.join(SRC, "script/build_area.sh")], capture_output=True, text=True, check=True).stdout.strip()
)
CXX_CASES = ["ils_instrument_timing/timing", "atmosphere_standard_jac/optical_depth_timing",
             "absco_hdf/timing", "l_rad_rt_lambertian/l_rad_timing",
             "standard_forward_model_timing/timing"]
FIXTURE = "lambertian_example_config"
CALLS = 200000


def python_fm():
    import refractor.framework as rf
    t = time.monotonic()
    m = rf.read_shelve(os.path.join(SRC, "test/unit/data/in/configuration_fixture",
                                    FIXTURE + ".bin.gz"))
    fm = m["forward_model"]
    for i in range(fm.num_channels):
        r = fm.radiance(i, False)
        assert r.spectral_range.data_ad.jacobian.shape[1] > 0
    print(f"seconds: {time.monotonic() - t}")


def python_calls():
    import refractor.framework as rf
    m = rf.read_shelve(os.path.join(SRC, "test/unit/data/in/configuration_fixture",
                                    FIXTURE + ".bin.gz"))
    fm = m["forward_model"]
    sv = m["state_vector"]
    t = time.monotonic()
    total = 0.0
    for _ in range(CALLS):
        total += fm.num_channels
        total += sv.state[0]
        total += rf.DoubleWithUnit(1.0, "m").convert(rf.Unit("cm")).value
    assert total > 0
    print(f"seconds: {time.monotonic() - t}")


def ctest_exports(build):
    """srcdir, abscodir and LUA_PATH as the build's ctest_wrap.sh sets them."""
    out = []
    with open(os.path.join(build, "test/ctest_wrap.sh")) as f:
        for line in f:
            if re.match(r"export (srcdir|abscodir|LUA_PATH)=", line):
                out.append(line.strip())
    return "; ".join(out)


def pixi():
    for d in os.environ.get("PATH", "").split(":"):
        if os.access(os.path.join(d, "pixi"), os.X_OK):
            return os.path.join(d, "pixi")
    return os.path.expanduser("~/.pixi/bin/pixi")


def run_one(build, env_dir, workload, log):
    if workload.startswith("cxx:"):
        cmd = (f"{ctest_exports(build)}; export L2_FP_TIMING_CHECK=1; cd {build}/test && "
               f"./test_all --run_test={workload[4:]}")
    else:
        cmd = (f"source $CONDA_PREFIX/setup_fp_env.sh; export abs_top_srcdir={SRC}; "
               f"cd {AREA}; python {os.path.abspath(__file__)} _{workload}")
    p = pixi()
    full = ["env", "-i", f"HOME={os.environ['HOME']}", f"USER={os.environ.get('USER', '')}",
            "TERM=dumb", f"PATH={os.path.dirname(p)}:/usr/bin:/bin",
            p, "run", "--manifest-path", env_dir, "bash", "-c", cmd]
    load = os.getloadavg()[0]
    t = time.monotonic()
    with open(log, "w") as f:
        rc = subprocess.call(full, stdout=f, stderr=subprocess.STDOUT)
    wall = time.monotonic() - t
    if not workload.startswith("cxx:"):
        with open(log) as f:
            m = re.search(r"^seconds: (\S+)", f.read(), re.MULTILINE)
        wall = float(m.group(1)) if m else None
    return rc, wall, load


def record(a):
    logdir = os.path.splitext(a.out)[0] + "-logs"
    os.makedirs(logdir, exist_ok=True)
    workloads = [f"cxx:{c}" for c in CXX_CASES] + ["python_fm", "python_calls"]
    res = {w: {"seconds": [], "load_before": []} for w in workloads}
    status = 0
    for r in range(a.runs):
        for w in workloads:
            log = os.path.join(logdir, f"{w.replace(':', '_').replace('/', '_')}-{r}.log")
            rc, wall, load = run_one(a.build, a.env, w, log)
            print(f"run {r} {w}: rc {rc}, {wall} s, load {load:.2f}", flush=True)
            if rc != 0 or wall is None:
                status = 1
                continue
            res[w]["seconds"].append(round(wall, 3))
            res[w]["load_before"].append(round(load, 2))
    for w in workloads:
        res[w]["best"] = min(res[w]["seconds"], default=None)
    out = {"build": a.build, "date": time.strftime("%Y-%m-%d"), "runs": a.runs,
           "python_calls_iterations": CALLS, "workloads": res}
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    return status


def compare(a):
    with open(a.baseline) as f:
        base = json.load(f)["workloads"]
    with open(a.out) as f:
        cur = json.load(f)["workloads"]
    status = 0
    for w, b in base.items():
        c = cur.get(w, {}).get("best")
        if c is None or b["best"] is None:
            print(f"{w:50s} missing")
            status = 1
            continue
        rel = 100 * (c / b["best"] - 1)
        flag = "  SLOWER" if rel > a.threshold else ""
        print(f"{w:50s} {b['best']:9.3f} s -> {c:9.3f} s  {rel:+6.1f}%{flag}")
        status |= bool(flag)
    return status


def main():
    if len(sys.argv) == 2 and sys.argv[1] in ("_python_fm", "_python_calls"):
        globals()[sys.argv[1][1:]]()
        return 0
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="action", required=True)
    r = sub.add_parser("record")
    r.add_argument("out")
    r.add_argument("--build", default=os.path.join(AREA, "build-release"))
    r.add_argument("--env", default=os.path.join(AREA, "pixi-env-release"))
    r.add_argument("--runs", type=int, default=5)
    c = sub.add_parser("compare")
    c.add_argument("baseline")
    c.add_argument("out")
    c.add_argument("--threshold", type=float, default=5.0)
    a = p.parse_args()
    return record(a) if a.action == "record" else compare(a)


if __name__ == "__main__":
    sys.exit(main())
