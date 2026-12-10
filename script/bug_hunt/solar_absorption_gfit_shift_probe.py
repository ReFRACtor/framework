# Bug 24: SolarAbsorptionGfitFile's values against
# test/unit/data/expected/solar_absorption_gfit_file/absorption.
# Hypothesis: f93363c0 (2020-10-28) passes fzero = min(wn) to the Fortran
# solar_pts, which computes V(i) = fzero + i*grid for i = 1..NCP, while the
# C++ interpolates as if spts_calc(i) were at fzero + i*grid for i = 0..NCP-1,
# so the result is shifted by one grid step: res(i) = true value at wn(i+1).
# Usage: python solar_absorption_gfit_shift_probe.py <framework source dir>
import re
import sys

import numpy as np
import refractor.framework as rf

src = sys.argv[1]
def read_blitz(txt):
    arrs = []
    for m in re.finditer(r"\(0,(\d+)\)\s*\[([^\]]*)\]", txt):
        arrs.append(np.array([float(v) for v in m.group(2).split()]))
    return arrs
with open(src + "/test/unit/data/expected/solar_absorption_gfit_file/absorption") as f:
    txt = f.read()
wn, expt = read_blitz(txt)
fname = src + "/input/common/input/solar_merged.108"
s = rf.SolarAbsorptionGfitFile(fname, 1.0)
res = s.solar_absorption_spectrum(rf.SpectralDomain(wn, rf.Unit("cm^-1"))).spectral_range.data
grid = wn[1] - wn[0]
print("n points", len(wn), "grid", grid)
print("max |res - expected|                     ", np.max(np.abs(res - expt)))
print("max |res[i] - expected[i+1]| (shift by 1) ", np.max(np.abs(res[:-1] - expt[1:])))
# Ask for the grid one step lower: with the off-by-one the values then fall on wn
res2 = s.solar_absorption_spectrum(rf.SpectralDomain(wn - grid, rf.Unit("cm^-1"))).spectral_range.data
print("max |res(wn - grid) - expected|           ", np.max(np.abs(res2 - expt)))
