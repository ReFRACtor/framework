import numpy as np
from numpy.testing import assert_array_equal

import refractor.framework as rf


def _spectrum():
    jac = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    return rf.Spectrum(rf.SpectralDomain(np.array([10.0, 11.0, 12.0]), np.array([1, 2, 3], dtype=np.int32),
                                         rf.Unit("cm^-1")),
                       rf.SpectralRange(rf.ArrayAd_double_1(np.array([1.0, 2.0, 3.0]), jac),
                                        rf.Unit("sr^-1"), np.array([0.1, 0.2, 0.3])))


# Origin: the review of Phase FD, 2026-12-29: with deep copies in C++ this
# changed a temporary object
def test_spectral_range_is_the_spectrum_s_own():
    s = _spectrum()
    s.spectral_range.data_ad[1] = rf.AutoDerivativeDouble(5.0, np.array([7.0, 8.0]))
    assert_array_equal(s.value, [1.0, 5.0, 3.0])
    assert_array_equal(s.spectral_range.data_ad.jacobian, [[1.0, 2.0], [7.0, 8.0], [5.0, 6.0]])
    # The rest is there too
    assert_array_equal(s.spectral_range.uncertainty, [0.1, 0.2, 0.3])
    assert s.units.name == rf.Unit("sr^-1").name
    assert_array_equal(s.spectral_domain.data, [10.0, 11.0, 12.0])
    assert_array_equal(s.spectral_domain.sample_index, [1, 2, 3])


def test_copy_is_not_shared():
    s = _spectrum()
    c = s.copy()
    s.spectral_range.data_ad[0] = rf.AutoDerivativeDouble(9.0, np.zeros(2))
    assert s.value[0] == 9.0
    assert_array_equal(c.value, [1.0, 2.0, 3.0])


def test_part_outlives_the_spectrum():
    sr = _spectrum().spectral_range
    assert_array_equal(sr.data, [1.0, 2.0, 3.0])
    assert sr.data_ad.number_variable == 2
