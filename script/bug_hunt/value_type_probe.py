# Probe of the value types as python sees them: what a plain call accepts or returns.
#
# Origin: plan review of 2026-12-07 (claude_notes/architecture_review_2026-12-07.md), bug list rows 16 to 20.
# Run with the installed package: python value_type_probe.py
# Result of 2026-12-07 (SWIG build, python 3.13): 877 names; str(DoubleWithUnit(1, "m")) is "1 mh";
# ArrayAd[-1] and ArrayAd_2[5, 5] on a 2x2 read out of bounds; a 3 value with a 5x2 jacobian is accepted;
# SpectralRange.copy() loses the uncertainty; a wrong-size uncertainty is accepted; the four
# StateMappingInerpolate* names the creators call don't exist.
import numpy as np
import refractor.framework as rf

def show(label, f):
    try:
        print(f"{label}: {f()!r}")
    except Exception as e:
        print(f"{label}: raises {type(e).__name__}: {str(e).splitlines()[0][:90]}")

print("names in rf:", len([n for n in dir(rf) if not n.startswith('__')]))
show("str(DoubleWithUnit(1,'m'))", lambda: str(rf.DoubleWithUnit(1, "m")))
show("DoubleWithUnit == DoubleWithUnit", lambda: rf.DoubleWithUnit(1, "m") == rf.DoubleWithUnit(1, "m"))
show("DoubleWithUnit * 2", lambda: rf.DoubleWithUnit(1, "m") * 2)
a = rf.ArrayAd_double_1(np.array([1.0, 2.0, 3.0]), np.zeros((3, 2)))
show("ArrayAd[2]", lambda: a[2].value)
show("ArrayAd[-1]", lambda: a[-1].value)
show("ArrayAd[3]", lambda: a[3].value)
show("ArrayAd(zeros(3), zeros((5,2))) accepted", lambda: rf.ArrayAd_double_1(np.zeros(3), np.zeros((5, 2))).rows)
a2 = rf.ArrayAd_double_2(np.arange(4.0).reshape(2, 2), np.zeros((2, 2, 1)))
show("ArrayAd_2 [5,5] on 2x2", lambda: a2[5, 5].value)
sr = rf.SpectralRange(np.array([1.0, 2.0]), rf.Unit("W / m^2 / sr / cm^-1"), np.array([0.1, 0.2]))
show("SpectralRange.uncertainty shape", lambda: sr.uncertainty.shape)
show("SpectralRange.copy().uncertainty shape", lambda: sr.copy().uncertainty.shape)
show("SpectralRange with wrong-size uncertainty", lambda: rf.SpectralRange(np.array([1.0, 2.0]), rf.Unit("m"), np.array([0.1, 0.2, 0.3, 0.4])).uncertainty.shape)
show("pressure enum is int", lambda: type(rf.Pressure.DECREASING_PRESSURE).__name__)
show("has StateMappingInerpolateLinearLinear (typo name)", lambda: hasattr(rf, "StateMappingInerpolateLinearLinear"))
show("has StateMappingInterpolateLinearLinear", lambda: hasattr(rf, "StateMappingInterpolateLinearLinear"))
show("leaked rf.np / rf.os / rf.plt", lambda: (hasattr(rf, "np"), hasattr(rf, "os"), hasattr(rf, "plt")))
