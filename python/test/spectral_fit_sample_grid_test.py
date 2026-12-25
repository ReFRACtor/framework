# Tests of the python SpectralFitSampleGrid (refractor/framework/director/
# spectral_fit.py), a retrievable shift and squeeze of an instrument grid,
# and of SpectrumEffectNone (spectrum_effect_none.py).
import numpy as np

import refractor.framework as rf
from test_support import *


wvl = np.linspace(0.76, 0.77, 5)


# Origin: plan FT9 step 5. F0 step 9, bug 173: clone() built the copy with
# three arguments (spectral_fit.py:58), without the sensor name the
# constructor needs, so it raised TypeError. The copy has the coefficients
# and grid of the original.
def test_spectral_fit_sample_grid_clone():
    sd = rf.SpectralDomain(wvl, rf.Unit("micron"))
    g = rf.SpectralFitSampleGrid(0.001, 1.0, sd, "A")
    sv = rf.StateVector()
    sv.add_observer(g)
    sv.update_state(np.array([0.002, 1.5]))
    c = g.clone()
    assert type(c) is rf.SpectralFitSampleGrid
    assert c.sub_state_identifier == "spectral_fit/A"
    assert c.coefficient.value == approx([0.002, 1.5])
    np.testing.assert_allclose(c.sample_grid.data, 0.002 + 1.5 * wvl,
                               rtol=1e-14)
