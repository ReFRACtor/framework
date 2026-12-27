# SpectralDomain, SpectralRange, Spectrum and NamedSpectrum: bad input, and
# copy().

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

NM = rf.Unit("nm")


# Origin: plan FT7: wrong rank, a string, a unit string where a Unit is wanted
def test_spectral_domain_wrong_arguments():
    with pytest.raises(TypeError):
        rf.SpectralDomain(np.zeros((2, 2)), NM)
    with pytest.raises(TypeError):
        rf.SpectralDomain("abc", NM)
    with pytest.raises(TypeError):
        rf.SpectralDomain(np.arange(3.0), "nm")


# Origin: plan FT7: the sample index must be as long as the data
def test_spectral_domain_sample_index_size():
    with pytest.raises(RuntimeError, match="same size"):
        rf.SpectralDomain(np.arange(3.0), np.arange(2, dtype=np.int32), NM)


# Origin: plan FT7: units that are not a length or its inverse are refused
# by the constructor; converting to units that don't fit is refused
def test_spectral_domain_units_checked():
    with pytest.raises(RuntimeError, match="Length or Length"):
        rf.SpectralDomain(np.arange(3.0), rf.Unit("K"))
    with pytest.raises(RuntimeError, match="not commensurate"):
        rf.SpectralDomain(np.arange(3.0), rf.Unit("m")).convert_wave("K")
    with pytest.raises(RuntimeError, match="Parsing of unit string"):
        rf.SpectralDomain(np.arange(3.0), NM).convert_wave("blah")


# Origin: plan FT7: empty data is accepted, NaN and a zero wavelength pass
# through to the wavenumber (nan, inf) without an error
def test_spectral_domain_empty_nan_and_zero():
    sd = rf.SpectralDomain(np.zeros(0), NM)
    assert sd.data.shape == (0,) and sd.wavenumber().shape == (0,)
    assert np.isnan(rf.SpectralDomain(np.array([np.nan, 1.0]), NM).wavenumber()[0])
    assert np.all(np.isinf(rf.SpectralDomain(np.zeros(3), NM).wavenumber()))


# Origin: plan FT7
def test_spectral_range_wrong_arguments():
    with pytest.raises(RuntimeError, match="Parsing of unit string"):
        rf.SpectralRange(np.arange(3.0), "blah")
    with pytest.raises(TypeError):
        rf.SpectralRange(np.zeros((2, 2)), rf.Unit("W"))
    assert rf.SpectralRange(np.zeros(0), rf.Unit("W")).data.shape == (0,)


# Origin: plan FT7: domain and range of different sizes
def test_spectrum_size_mismatch():
    sd = rf.SpectralDomain(np.arange(3.0), NM)
    sr = rf.SpectralRange(np.arange(4.0), rf.Unit("W"))
    with pytest.raises(RuntimeError, match="aren't the same size"):
        rf.Spectrum(sd, sr)


# Origin: plan FT7
def test_spectrum_empty():
    s = rf.Spectrum(rf.SpectralDomain(np.zeros(0), NM), rf.SpectralRange(np.zeros(0), rf.Unit("W")))
    assert s.spectral_range.data.shape == (0,)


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


def _sr():
    return rf.SpectralRange(rf.ArrayAd_double_1(np.arange(3.0), np.ones((3, 2))), rf.Unit("W"),
                            np.array([0.1, 0.2, 0.3]))


def _sd():
    return rf.SpectralDomain(np.arange(3.0) + 1, np.array([5, 6, 7], dtype=np.int32), NM)


def _check_sr_copy(c, o):
    assert list(c.data) == list(o.data)
    assert np.array_equal(c.data_ad.jacobian, o.data_ad.jacobian)
    assert list(c.uncertainty) == list(o.uncertainty)
    assert c.units.name == o.units.name


def _check_sd_copy(c, o):
    assert list(c.data) == list(o.data)
    assert list(c.sample_index) == list(o.sample_index)
    assert c.units.name == o.units.name


# copy() is a deep copy that keeps everything: the uncertainty, the sample
# index, the Jacobian.
# Origin: F0 step 9, bugs 18 and 32
def test_spectral_range_and_domain_copy():
    sr = _sr()
    _check_sr_copy(sr.copy(), sr)
    sd = _sd()
    _check_sd_copy(sd.copy(), sd)
    # without the optional parts
    assert rf.SpectralRange(np.arange(3.0), rf.Unit("W")).copy().uncertainty.shape == (0,)
    assert rf.SpectralDomain(np.arange(3.0), NM).copy().sample_index.shape == (0,)


# Origin: F0 step 9, bug 32
def test_spectrum_and_named_spectrum_copy():
    s = rf.Spectrum(_sd(), _sr())
    c = s.copy()
    assert isinstance(c, rf.Spectrum)
    _check_sr_copy(c.spectral_range, s.spectral_range)
    _check_sd_copy(c.spectral_domain, s.spectral_domain)
    ns = rf.NamedSpectrum(_sd(), _sr(), "a_name", 2)
    c = ns.copy()
    assert isinstance(c, rf.NamedSpectrum)
    assert c.name == "a_name" and c.index == 2
    _check_sr_copy(c.spectral_range, ns.spectral_range)
    _check_sd_copy(c.spectral_domain, ns.spectral_domain)
