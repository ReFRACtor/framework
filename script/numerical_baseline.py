#!/usr/bin/env python3
"""Record or compare the numerical baseline of framework (plan F0 steps 3 and 8).

For each configuration fixture (test/unit/data/in/configuration_fixture/*.bin.gz), the
forward model's radiance and Jacobian for every channel are computed and written to
one .npz file per fixture. A later run compares with them, so a change to the C++
standard, the compiler flags or the bindings that moves the numbers is seen: the
golden archives see what is serialized, this sees what is computed.

  numerical_baseline.py record <dir>         write <dir>/<fixture>.npz
  numerical_baseline.py compare <dir> [--rtol R] [--only FIXTURE ...]
                                             compare with <dir>, report the largest
                                             relative difference per fixture and
                                             channel; exit 1 if any exceeds R
                                             (default 1e-12)

Run it with the installed package of the build being measured, after sourcing that
environment's setup_fp_env.sh (abs_top_srcdir and abscodir set as for the tests).
The full fixture windows are slow in a Debug build: use a Release one.
The values depend on the ABSCO tables: record and compare with the same ones.
"""
import argparse
import glob
import os
import sys
import time

import numpy as np

SRC = os.path.realpath(os.path.join(os.path.dirname(__file__), ".."))
FIXTURES = os.path.join(SRC, "test/unit/data/in/configuration_fixture")


def compute(fname):
    import refractor.framework as rf
    m = rf.read_shelve(fname)
    fm = m["forward_model"]
    out = {}
    for i in range(fm.num_channels):
        r = fm.radiance(i, False)
        sr = r.spectral_range
        out[f"radiance_{i}"] = np.array(sr.data)
        out[f"jacobian_{i}"] = np.array(sr.data_ad.jacobian)
        out[f"wavenumber_{i}"] = np.array(r.spectral_domain.wavenumber())
    return out


ONLY = []


def fixtures():
    return sorted(f for f in glob.glob(os.path.join(FIXTURES, "*.bin.gz"))
                  if not ONLY or name(f) in ONLY)


def name(fname):
    return os.path.basename(fname).replace(".bin.gz", "")


def record(d):
    os.makedirs(d, exist_ok=True)
    for f in fixtures():
        t = time.time()
        out = compute(f)
        np.savez(os.path.join(d, name(f) + ".npz"), **out)
        print(f"{name(f)}: {len(out) // 3} channels, {time.time() - t:.0f} s", flush=True)


def compare(d, rtol):
    worst = 0.0
    bad = False
    for f in fixtures():
        ref = np.load(os.path.join(d, name(f) + ".npz"))
        out = compute(f)
        for k in sorted(out):
            a, e = out[k], ref[k]
            if a.shape != e.shape:
                print(f"{name(f)} {k}: shape {a.shape} against {e.shape}")
                bad = True
                continue
            scale = np.max(np.abs(e)) if e.size else 0.0
            diff = np.max(np.abs(a - e)) / scale if scale > 0 else np.max(np.abs(a - e), initial=0.0)
            worst = max(worst, diff)
            flag = "  EXCEEDS" if diff > rtol else ""
            if diff > 0 or flag:
                print(f"{name(f)} {k}: largest difference {diff:.3g} of the largest value{flag}")
            bad = bad or diff > rtol
    print(f"largest relative difference over all: {worst:.3g} (tolerance {rtol:g})")
    return 1 if bad else 0


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("action", choices=["record", "compare"])
    p.add_argument("dir")
    p.add_argument("--rtol", type=float, default=1e-12)
    p.add_argument("--only", action="append", default=[], metavar="FIXTURE",
                   help="only this fixture (e.g. lambertian_example_config); repeatable")
    a = p.parse_args()
    ONLY.extend(a.only)
    if a.action == "record":
        record(a.dir)
        return 0
    return compare(a.dir, a.rtol)


if __name__ == "__main__":
    sys.exit(main())
