# Bug 157: the gas optical depth's Jacobian with respect to the surface
# pressure agrees with finite differences only to about 5e-4 (the single
# scattering albedo to 1.4e-3), every other column to 1e-6. Is it the
# finite difference (its step, kinks of the pressure interpolation) or the
# chain rule?
#
# For the lambertian configuration fixture, the column O2 and per layer gas
# optical depth at one wavenumber of each band: the analytic derivative with
# respect to the surface pressure against one-sided and central differences
# of several steps.
#
# Origin: plan F0 step 9, bug list row 157.
# Run with the installed package (abscodir set to the full tables):
#   python surface_pressure_fd_probe.py
# Result: see the comment at the end of this file.
import numpy as np
import refractor.framework as rf

F = ("/data2/smythdata/refractor-framework/test/unit/data/in/configuration_fixture/"
     "lambertian_example_config.bin.gz")
c = rf.read_shelve(F)
sv = c["state_vector"]
atm = c["atmosphere"]
absorber = atm.absorber
names = list(sv.state_vector_name)
ips = next(i for i, n in enumerate(names) if "Surface Pressure" in n)
x0 = np.array(sv.state).copy()
print("surface pressure element", ips, names[ips], x0[ips])


def od(wn, spec):
    t = absorber.optical_depth_each_layer(wn, spec)
    return np.array(t.value).sum(axis=1), np.array(t.jacobian).sum(axis=1)


def at(x, wn, spec):
    sv.update_state(x)
    return od(wn, spec)


def run(label):
  print(f"\n=== {label}")
  for wn, spec in [(13000.0, 0), (6200.0, 1), (4820.0, 2)]:
      v0, j0 = at(x0, wn, spec)
      ana = j0[:, ips]
      print(f"\nwn {wn}: layer od {v0.min():.3e} .. {v0.max():.3e}")
      for h in [100.0, 10.0, 1.0, 0.1, 0.01]:
          xp = x0.copy(); xp[ips] += h
          xm = x0.copy(); xm[ips] -= h
          vp, _ = at(xp, wn, spec)
          vm, _ = at(xm, wn, spec)
          fwd = (vp - v0) / h
          cen = (vp - vm) / (2 * h)
          scale = np.abs(ana).max()
          print(f"  h {h:7.2f} Pa: max|ana - fwd|/max|ana| {np.abs(ana - fwd).max() / scale:.2e}"
                f"  max|ana - central|/max|ana| {np.abs(ana - cen).max() / scale:.2e}"
                f"  worst layer (fwd) {np.argmax(np.abs(ana - fwd))}")
      sv.update_state(x0)


run("the configuration's AbsorberAbsco (10 sublayers)")
# The same absorber with more sublayers: if the difference is the
# derivative of Simpson's rule's error (the chain rule differentiates the
# exact integral, the finite difference the quadrature of moved points), it
# drops as the quadrature gets finer.
gases = [absorber.gas_name(i) for i in range(absorber.number_species)]
for nsub in [40, 160]:
    a0 = c["atmosphere"].absorber
    vmr = rf.vector_absorber_vmr([a0.absorber_vmr(g) for g in gases])
    gabs = rf.vector_gas_absorption([a0.gas_absorption(g) for g in gases])
    a2 = rf.AbsorberAbsco(vmr, atm.pressure, atm.temperature, atm.altitude_obj, gabs,
                          atm.constant, nsub)
    sv.add_observer(a2)
    sv.update_state(x0)
    absorber = a2
    run(f"AbsorberAbsco with {nsub} sublayers")

# Result of 2026-12-10 (Debug build, full ABSCO tables), the largest
# relative difference over the layers, central difference at h = 0.01 Pa
# (forward and central differences agree from h = 1 Pa down, so the step
# is not the cause):
#   sublayers      13000 cm^-1   6200 cm^-1   4820 cm^-1
#   10 (default)   4.8e-4        7.7e-4       1.0e-4
#   40             3.0e-4        4.4e-4       4.5e-5
#   160            1.2e-4        2.4e-4       1.5e-5
# The difference doesn't depend on the step and gets smaller with a finer
# quadrature. AbsorberAbsco::tau_gas_der differentiates the exact layer
# integral (the integrand at the layer edges times the edges' derivatives,
# the fundamental theorem of calculus), while the finite difference
# differentiates Simpson's rule on sublayer points that move with the
# surface pressure. The two differ by the derivative of the quadrature
# error. It falls slowly (about n^-1/2, not the n^-4 of Simpson's rule on
# a smooth integrand), as expected when the integrand has kinks inside the
# sublayers (the linear interpolations of the tables in pressure).
