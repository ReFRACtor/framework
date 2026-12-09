#!/usr/bin/env python3
"""Watch this user's build and test processes for ones that may be hung.

A process is reported when it has run longer than the estimate for its kind
(below), or when its CPU time hasn't moved for --idle minutes (waiting on
something that never comes). Reported doesn't mean killed: the session that
started the job looks at it (what it is, whether its output still moves) and
decides. Each process is reported once (the state file remembers it).

  watch_jobs.py [--state FILE] [--interval S] [--idle MIN] [--once]

It runs until something new is reported, prints it and exits, so it can be a
background command whose completion is the notification; start it again after
looking. --once checks one time and exits 0 whether or not it found anything.

Lesson from geocal (2026-12) and framework's F0 (2026-12-09: twelve
LIDORT/VLIDORT suites spun for 11 hours in a ReleaseFast build before anyone
looked): a long job is watched against an estimate, not only waited for.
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
    ("compiler", r"cc1plus|cc1|f951", None, 15),
    ("swig", r"swig", None, 15),
    ("cmake", r"cmake", None, 20),
    ("pixi install", r"pixi", r"\b(install|update)\b", 30),
]


# These wait on a child that does the work: idle is normal for them.
WRAPPERS = {"ctest", "ninja", "cmake", "pixi install"}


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
    prog = os.path.basename(args.split()[0])
    for name, exe, pat, est in KINDS:
        if re.fullmatch(exe, prog) and (pat is None or re.search(pat, args)):
            return name, est
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--state", default=os.path.expanduser("~/.cache/watch_jobs_state.json"))
    p.add_argument("--interval", type=int, default=60)
    p.add_argument("--idle", type=float, default=15, help="minutes without CPU time")
    p.add_argument("--once", action="store_true")
    a = p.parse_args()
    try:
        reported = set(json.load(open(a.state)))
    except (OSError, ValueError):
        reported = set()
    last_cpu = {}  # pid -> (cpu seconds, time it last changed)
    while True:
        now = time.time()
        found = []
        live = set()
        for pid, etimes, cpu, stat, args in processes():
            k = kind_of(args)
            if k is None:
                continue
            name, est = k
            key = f"{pid}:{start_ticks(pid)}"  # pids get reused
            live.add(key)
            prev = last_cpu.get(key)
            if prev is None or prev[0] != cpu:
                last_cpu[key] = (cpu, now)
            idle = (now - last_cpu[key][1]) / 60
            why = None
            if etimes / 60 > est:
                why = f"running {etimes / 60:.0f} min, estimate {est} min"
            elif idle > a.idle and not stat.startswith("R") and name not in WRAPPERS:
                why = f"no CPU time for {idle:.0f} min"
            if why and key not in reported:
                reported.add(key)
                found.append(f"{name} pid {pid} ({why}; cpu {cpu / 60:.0f} min, state {stat}): "
                             f"{args[:200]}")
        reported &= live
        os.makedirs(os.path.dirname(a.state), exist_ok=True)
        json.dump(sorted(reported), open(a.state, "w"))
        for f in found:
            print(f, flush=True)
        if found or a.once:
            return 0
        time.sleep(a.interval)


if __name__ == "__main__":
    sys.exit(main())
