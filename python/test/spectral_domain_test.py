# Bad input to SpectralDomain, SpectralRange and Spectrum.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# An uncertainty must be as long as the data, or empty; the data_ad setter
# keeps that.
# Origin: F0 step 9, bug 19
def test_spectral_range_uncertainty_size():
    w = rf.Unit("W")
    with pytest.raises(RuntimeError, match="uncertainty"):
        rf.SpectralRange(np.arange(3.0), w, np.ones(2))
    with pytest.raises(RuntimeError, match="uncertainty"):
        rf.SpectralRange(rf.ArrayAd_double_1(np.arange(3.0)), w, np.ones(4))
    with pytest.raises(RuntimeError, match="uncertainty"):
        rf.SpectralRange(np.arange(3.0), "W", np.ones(4))
    sr = rf.SpectralRange(np.arange(3.0), w, np.ones(3))
    assert sr.uncertainty.shape == (3,)
    with pytest.raises(RuntimeError, match="uncertainty"):
        sr.data_ad = rf.ArrayAd_double_1(np.arange(4.0))
    assert sr.data.shape == (3,)
    sr.data_ad = rf.ArrayAd_double_1(np.arange(3.0) + 1)
    assert list(sr.data) == [1.0, 2.0, 3.0]
    # no uncertainty: any size
    sr = rf.SpectralRange(np.arange(3.0), w, np.zeros(0))
    assert sr.uncertainty.shape == (0,)
    sr.data_ad = rf.ArrayAd_double_1(np.arange(5.0))
    assert sr.data.shape == (5,)
    assert rf.SpectralRange(np.arange(3.0), w).uncertainty.shape == (0,)
