# Probe of GroundPiecewise's serialization: a GroundLambertianPiecewise (or
# GroundEmissivityPiecewise) read back from a pickle has no ground_interp,
# because GroundPiecewise::serialize (lib/Interface/ground_piecewise.cc)
# doesn't call split_member and its load(), which rebuilds ground_interp,
# never runs.
#
# Origin: plan FT3(a), bug 81 (the C++ round trip table,
# lib/Implementation/serialize_all_instances_implementation.cc, can't
# show it as an expected failure: it is a crash).
# Run with the installed package: python ground_piecewise_round_trip_probe.py
# Result of 2026-12-07 (Debug build): the first surface_parameter prints
# [0.25], the one on the copy aborts the interpreter (exit 134) on
# "Assertion `px != 0' failed" in boost::shared_ptr<LinearInterpolate<...>>.
import pickle
import numpy as np
import refractor.framework as rf

points = rf.ArrayWithUnit_double_1(np.array([12900.0, 13000, 13100]),
                                   rf.Unit("cm^-1"))
g = rf.GroundLambertianPiecewise(points, np.array([0.1, 0.2, 0.3]))
print(g.surface_parameter(13050, 0).value)
g2 = pickle.loads(pickle.dumps(g))
print("read back", flush=True)
print(g2.surface_parameter(13050, 0).value)
