"""The Greek matrix VLidortRtDriver gives VLIDORT, against VLIDORT's own
F-matrix supplement (vfzmat), for one aerosol of framework's tables.

Origin: bug 193, triage T16 (ruled 2026-12-13).

The expansion coefficients of an aerosol (de Rooij: a1, a2, a3, a4, b1, b2)
are expanded to the scattering matrix (vfzmat_ExpandCoeffs), vfzmat_Master
develops that into coefficients again, and its documented convention
(vfzmat_Master.f90, "Convention for using FMatCoeffs output to get VLIDORT
Greekmat input") puts them into the 16 slots. The driver is given the same
coefficients, and the slots it fills are compared. Exits with 1 if a slot
differs.

Run in a build's pixi environment, after sourcing setup_fp_env.sh:
  python script/bug_hunt/vlidort_greek_sign_probe.py

2026-12-27, before the fix: vfzmat gives back the coefficients to 1e-11, and slot
(3,4) differs in sign: -b2 by vfzmat, +b2 from the driver.
"""
import ctypes
import os
import sys

import h5py
import numpy as np

import refractor.framework as rf

TOP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")
NCOEFF = 30
# 0-based greek slot: (sign, 0-based coefficient), from vfzmat_Master.f90
VFZMAT_SLOTS = {0: (1, 0), 1: (-1, 4), 4: (-1, 4), 5: (1, 1),
                10: (1, 2), 11: (-1, 5), 14: (1, 5), 15: (1, 3)}

vlid = ctypes.CDLL(os.path.join(sys.prefix, "lib", "libvlidort.so"))


def i(v):
    return ctypes.byref(ctypes.c_int(v))


def d(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def through_vfzmat(coeff):
    """coeff[L, 0:6] to the scattering matrix and back"""
    ang = np.linspace(0, 180, 721)
    n = len(ang)
    cosine = np.asfortranarray(np.cos(np.deg2rad(ang))[::-1])
    c = np.asfortranarray(coeff)
    fmat = np.zeros((n, 6), order="F")
    vlid.__getattr__("__vfzmat_expandcoeffs_m_MOD_vfzmat_expandcoeffs")(
        i(n), i(NCOEFF), i(n), i(NCOEFF), i(4), d(cosine), d(c), d(fmat))
    one = np.array([30.0])
    geom = np.asfortranarray([[30.0, 20.0, 10.0]])
    inf = np.asfortranarray(fmat[np.newaxis, :, :])
    out_f = [np.zeros((1, 1, 6), order="F") for _ in range(2)]
    out_z = [np.zeros((1, 1, 4, 4), order="F") for _ in range(2)]
    res = np.zeros((1, NCOEFF + 1, 6), order="F")
    vlid.__getattr__("__vfzmat_master_m_MOD_vfzmat_master")(
        i(NCOEFF), i(1), i(1), i(1), i(1), i(1),
        i(n), i(n), d(ang), d(inf), i(1),
        i(1), i(1), i(1), i(0),
        i(NCOEFF), i(1), i(4), i(1), i(1), i(1), i(1),
        i(0), d(np.array([np.pi / 180])), d(one), d(one), d(one), d(geom),
        d(out_f[0]), d(out_f[1]), d(out_z[0]), d(out_z[1]), d(res))
    return res[0]


def through_driver(coeff):
    drv = rf.VLidortRtDriver(8, 16, False, 1, np.array([30.0]), False, 4)
    pf = np.zeros((NCOEFF + 1, 1, 6))
    pf[:, 0, :] = coeff
    pf = pf[:17]
    drv.reflectance_calculate(np.array([10.0, 0.0]), 40.0, 20.0, 30.0, 1,
                              np.array([0.1]), np.array([0.1]),
                              np.array([0.9]), pf)
    g = drv.vlidort_interface.vlidort_fixin.optical().ts_phasmoms_total_input()
    return np.array(g[:17, 0, :])


with h5py.File(os.path.join(TOP, "input/common/input/l2_aerosol_combined.h5")) as f:
    coeff = np.array(f["SO/Properties/phase_function_moment"][0, :NCOEFF + 1, :])
back = through_vfzmat(coeff)
print("largest difference, coefficients to matrix and back:", abs(back - coeff).max())
greek = through_driver(coeff)
bad = 0
for slot, (sign, k) in VFZMAT_SLOTS.items():
    want = sign * back[:17, k]
    diff = abs(greek[:, slot] - want).max()
    ok = diff < 1e-9
    bad += not ok
    print(f"({slot // 4 + 1},{slot % 4 + 1}) {'ok     ' if ok else 'DIFFERS'} "
          f"vfzmat {want[1:5]} driver {greek[1:5, slot]}")
sys.exit(bad != 0)
