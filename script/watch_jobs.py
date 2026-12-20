#!/usr/bin/env python3
"""Watch this user's build and test processes, and the machine's load and memory.

A process is reported when it has run longer than the estimate for its kind
(below), or when its CPU time hasn't moved for --idle minutes (waiting on
something that never comes). The machine is reported when its 5-minute load
average is above --max-load, when available memory is below --min-avail GB, or
when swap use has grown by more than --swap-growth GB since the watcher
started, with the top processes of every user (another project's session may
share the machine). Reported doesn't mean killed: the session that started the
job looks at it (what it is, whether its output still moves) and decides. Each
process is reported once (the state file remembers it); the load and memory
reports are repeated at most every --machine-repeat minutes.

  watch_jobs.py [--state FILE] [--interval S] [--idle MIN] [--max-load L]
                [--min-avail GB] [--swap-growth GB] [--machine-repeat MIN] [--scale F] [--once]

It runs until something new is reported, prints it and exits, so it can be a
background command whose completion is the notification; start it again after
looking. --once checks one time and exits 0 whether or not it found anything.

Lesson from geocal (2026-12) and framework's F0 (2026-12-09: twelve
LIDORT/VLIDORT suites spun for 11 hours in a ReleaseFast build before anyone
looked): a long job is watched against an estimate, not only waited for.
The load and memory checks were added by geocal to its copy (2026-12-11) and
taken back here (2026-12-12): frenchpeas (12 threads, 31 GB) is sluggish above
a load of about 14, and pytest -n 11 once stalled it for 15 minutes in swap.
Give each coordinating session its own --state.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

# (kind, the program's name, a pattern the rest of the command line must have
# or None, estimate in minutes). The first match
# wins. Estimates are generous: a Debug full build is about 10 to 20 minutes,
# a test_all suite seconds to a few minutes (long tests up to about 20), the
# python suite 10 to 30 minutes.
KINDS = [
    ("test_all suite", r"test_all", r"--run_test=", 20),
    ("test_all", r"test_all", None, 60),
    ("pytest", r"pytest|python3?(\.\d+)?", r"(^|[ /])pytest\b|-m pytest", 60),
    ("ctest", r"ctest", None, 120),
    ("ninja", r"ninja", None, 60),
    ("compiler", r"cc1plus|cc1|f951|clang(\+\+)?(-\d+)?", None, 15),
    ("linker", r"ld|ld\.gold|ld\.lld|collect2", None, 15),
    ("swig", r"swig", None, 15),
    ("cmake", r"cmake", None, 20),
    ("pixi install", r"pixi", r"\b(install|update)\b", 30),
    # The scripts, by name (bash runs them): a --clean check_all.sh of two
    # builds takes about two hours, ci_local.sh asan about four.
    ("check_all.sh", r"bash|sh", r"check_all\.sh", 240),
    ("ci_local.sh", r"bash|sh", r"ci_local\.sh", 480),
    ("test_build.sh", r"bash|sh", r"test_build\.sh", 180),
]


# These wait on a child that does the work: idle is normal for them.
WRAPPERS = {"ctest", "ninja", "cmake", "pixi install", "check_all.sh", "ci_local.sh", "test_build.sh"}


def processes():
    out = subprocess.run(["ps", "-u", str(os.getuid()), "-o", "pid=,etimes=,times=,stat=,args="],
                         capture_output=True, text=True).stdout
    for line in out.splitlines():
        parts = line.split(None, 4)
        if len(parts) < 5:
            continue
        pid, etimes, cputime, stat, args = parts
        yield int(pid), int(etimes), int(cputime), stat, args


def start_ticks(pid):
    try:
        with open(f"/proc/{pid}/stat") as f:
            return f.read().rsplit(")", 1)[1].split()[19]
    except OSError:
        return "gone"


def kind_of(args):
    if "watch_jobs.py" in args:
        return None
    words = args.split()
    prog = os.path.basename(words[0])
    # For a shell, look at its arguments only (the script's name), so that a
    # shell whose command line merely mentions a script isn't taken for it.
    target = " ".join(words[1:]) if prog in ("bash", "sh") else args
    for name, exe, pat, est in KINDS:
        if re.fullmatch(exe, prog) and (pat is None or re.search(pat, target)):
            return name, est
    return None


def meminfo():
    """Available memory and swap used, in GB."""
    v = {}
    with open("/proc/meminfo") as f:
        for line in f:
            key, val = line.split(":", 1)
            v[key] = int(val.split()[0]) / 1024 / 1024
    return v["MemAvailable"], v["SwapTotal"] - v["SwapFree"]


def top_processes(n=5):
    out = subprocess.run(["ps", "-e", "-o", "pid=,pcpu=,rss=,user=,args=", "--sort=-pcpu"],
                         capture_output=True, text=True).stdout.splitlines()[:n]
    return ["    " + line.strip()[:160] for line in out]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--state", default=os.path.expanduser("~/.cache/watch_jobs_state.json"))
    p.add_argument("--interval", type=int, default=60)
    p.add_argument("--idle", type=float, default=15, help="minutes without CPU time")
    p.add_argument("--max-load", type=float, default=15.0, help="5-minute load average")
    p.add_argument("--min-avail", type=float, default=3.0, help="GB of available memory")
    p.add_argument("--swap-growth", type=float, default=2.0, help="GB of swap growth")
    p.add_argument("--machine-repeat", type=float, default=30,
                   help="minutes between machine reports")
    p.add_argument("--scale", type=float, default=1.0,
                   help="multiply every estimate (a sanitizer or coverage build: 8; "
                   "its suites take up to about 100 minutes)")
    p.add_argument("--once", action="store_true")
    a = p.parse_args()
    try:
        state = json.load(open(a.state))
        reported = set(state.get("reported", []))
        last_machine = float(state.get("last_machine", 0))
    except (OSError, ValueError, AttributeError):  # AttributeError: the old list form
        reported, last_machine = set(), 0.0
    swap_start = meminfo()[1]
    last_cpu = {}  # key -> (cpu seconds, time it last changed)
    while True:
        now = time.time()
        found = []
        live = set()
        for pid, etimes, cpu, stat, args in processes():
            k = kind_of(args)
            if k is None:
                continue
            name, est = k
            est = est * a.scale
            key = f"{pid}:{start_ticks(pid)}"  # pids get reused
            live.add(key)
            prev = last_cpu.get(key)
            if prev is None or prev[0] != cpu:
                last_cpu[key] = (cpu, now)
            idle = (now - last_cpu[key][1]) / 60
            why = None
            if etimes / 60 > est:
                why = f"running {etimes / 60:.0f} min, estimate {est:.0f} min"
            elif idle > a.idle and not stat.startswith("R") and name not in WRAPPERS:
                why = f"no CPU time for {idle:.0f} min"
            if why and key not in reported:
                reported.add(key)
                found.append(f"{name} pid {pid} ({why}; cpu {cpu / 60:.0f} min, state {stat}): "
                             f"{args[:200]}")
        reported &= live
        load5 = os.getloadavg()[1]
        avail, swap = meminfo()
        machine = []
        if load5 > a.max_load:
            machine.append(f"load average (5 min) {load5:.1f} > {a.max_load}")
        if avail < a.min_avail:
            machine.append(f"available memory {avail:.1f} GB < {a.min_avail} GB")
        if swap - swap_start > a.swap_growth:
            machine.append(f"swap grew {swap - swap_start:.1f} GB (now {swap:.1f} GB)")
        if machine and (now - last_machine) / 60 > a.machine_repeat:
            last_machine = now
            found.append("machine: " + "; ".join(machine) + "; top processes:")
            found.extend(top_processes())
        os.makedirs(os.path.dirname(a.state), exist_ok=True)
        json.dump({"reported": sorted(reported), "last_machine": last_machine}, open(a.state, "w"))
        for f in found:
            print(f, flush=True)
        if found or a.once:
            return 0
        time.sleep(a.interval)


if __name__ == "__main__":
    sys.exit(main())
