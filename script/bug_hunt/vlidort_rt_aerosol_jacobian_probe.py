# Probe of VlidortRt's Jacobian with respect to the aerosol against central finite differences,
# with VLIDORT's options changed one at a time.
#
# Origin: bug list row 222 (plan F1, "Before starting"): with bug 86 fixed the Jacobian still
# differs a little from the finite difference, by the same amount at every step size.
# Run with the installed package: python vlidort_rt_aerosol_jacobian_probe.py [case ...]
import os
import sys

import numpy as np
import refractor.framework as rf

F = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../test/unit/data/in/",
                 "configuration_fixture/lambertian_example_config.bin.gz")
WN = 13000.0
c = rf.read_shelve(F)
atm, sv = c.atmosphere, c.state_vector
names = list(sv.state_vector_name)
x0 = np.array(sv.state)
cols = [i for i, n in enumerate(names) if "erosol" in n][:6]
nspec = atm.number_spectrometer
sc = rf.StokesCoefficientConstant(np.tile([1.0, 0, 0], (nspec, 1)))


def run(label, nstream=4, nmoment=8, nstokes=3, setup=None, eps=1e-5, cls=None, verbose=False):
    a = [np.full(nspec, v) for v in (30.0, 10.0, 20.0)]
    if cls is rf.LidortRt:
        rt = rf.LidortRt(atm, sc, *a, False, nstream, nmoment, False)
    else:
        rt = rf.VlidortRt(atm, sc, *a, False, nstream, nmoment, False, nstokes)
    if setup:
        setup(rt.rt_driver)
    sv.update_state(x0)
    r = rt.stokes_and_jacobian_single_wn(WN, 0)
    jac = np.array(r.jacobian)[:, cols]
    fd = np.zeros_like(jac)
    for k, j in enumerate(cols):
        v = []
        for s in (1, -1):
            x = x0.copy()
            x[j] += s * eps
            sv.update_state(x)
            v.append(np.array(rt.stokes_single_wn(WN, 0)))
        fd[:, k] = (v[0] - v[1]) / (2 * eps)
    sv.update_state(x0)
    d = np.abs(jac - fd)
    print("%-44s" % label, " ".join("%s abs %.1e rel %.1e" % (n, d[i].max(), d[i].max() / np.abs(fd[i]).max())
                                   for i, n in enumerate("IQU"[:min(nstokes, jac.shape[0])])), flush=True)
    if verbose:
        for i in range(jac.shape[0]):
            for k, j in enumerate(cols):
                print("   ", "IQU"[i], names[j][-45:], "%.5e %.5e" % (jac[i, k], fd[i, k]))


def fourier0(d):
    d.vlidort_interface.vlidort_fixin.cont().ts_fourier_accuracy(0.0)


def nodeltam(d):
    d.vlidort_interface.vlidort_modin.mbool().ts_do_deltam_scaling(False)


def classical(d):
    d.vlidort_interface.vlidort_modin.mbool().ts_do_classical_solution(True)


def both(*f):
    return lambda d: [g(d) for g in f]


# VLIDORT keeps state between calculations, so cases with different numbers of Stokes parameters
# shouldn't share a process: give the names of the cases to run.
CASES = {
    "lidort": dict(cls=rf.LidortRt, nstokes=1),
    "nstokes1": dict(nstokes=1),
    "as_is": dict(verbose=True),
    "eps1e-4": dict(eps=1e-4),
    "fourier": dict(setup=fourier0),
    "nodeltam": dict(setup=nodeltam),
    "classical": dict(setup=classical),
    "fourier_nodeltam": dict(setup=both(fourier0, nodeltam)),
    "all_three": dict(setup=both(fourier0, nodeltam, classical)),
    "nmoment7": dict(nmoment=7),
    "nmoment16": dict(nmoment=16),
    "stream8": dict(nstream=8, nmoment=16),
}

if __name__ == "__main__":
    for n in sys.argv[1:] or CASES:
        try:
            run(n, **CASES[n])
        except Exception as e:
            print(n, "raised", str(e)[:300], flush=True)

# Result of 2026-12-25 (Debug, largest absolute difference for I, Q, U), as VLIDORT is and with the
# limit for degenerate eigenvalues (vlidort_solutions.f90, EIGENDEGEN) at 1e-8 instead of 1e-4:
#   lidort      2.3e-12
#   nstokes1    2.6e-12
#   as_is       2.7e-08 3.8e-09 4.3e-11    2.4e-12 8.0e-13 4.1e-13
#   classical   4.6e-10 2.8e-11 1.6e-12    2.6e-12 2.3e-13 1.7e-13
#   nmoment16   2.7e-08 3.8e-09 4.3e-11    2.4e-12 8.0e-13 4.1e-13
#   stream8     6.3e-10 1.0e-09 1.5e-10    3.3e-11 1.7e-12 8.6e-13
# fourier is the same as as_is.
