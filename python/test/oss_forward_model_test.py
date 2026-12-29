from datetime import datetime

import numpy as np
import refractor.framework as rf


from test_support import *

@require_serialize
def test_oss_forward_model(sample_low_stream_rt, sample_high_stream_rt):
    wn_starts = [2324.7, 2324.7, 2324.7]
    wn_ends = [2335.4, 2335.4, 2335.4]

    wn_step = 0.05
    num_spec = 3
    nm = rf.Unit("nm")
    deg = rf.Unit("deg")

    ils = []
    for spec_index in range(num_spec):
        sdom = rf.SpectralDomain(np.arange(wn_starts[spec_index], wn_ends[spec_index], wn_step), nm)
        sgrid = rf.SampleGridSpectralDomain(sdom, "BAND7")
        ils_identity = rf.IdentityIls(sgrid)
        ils.append(ils_identity)
    inst = rf.IlsInstrument(ils)

    swind = np.empty((3,1,2))
    swind[:,0,0] = wn_starts
    swind[:,0,1] = wn_ends
    swind = rf.ArrayWithUnit_double_3(swind, nm)
    swin = rf.SpectralWindowRange(swind)

    cfg = rf.HdfFile(unit_test_data + "lua/example_static_input.h5")
    rt = rf.LsiRt(sample_low_stream_rt, sample_high_stream_rt, cfg)

    t = datetime(2006, 9 , 14, 12, 27, 22, 1000)
    rf_t = rf.Time().parse_time(t.isoformat())
    lat = rf.DoubleWithUnit(77.1828918457, deg)
    solar_zen = rf.DoubleWithUnit(74.128288269, deg)
    solar_az = rf.DoubleWithUnit(167.495071411, deg)
    elevation = rf.DoubleWithUnit(416, rf.Unit("m"))
    constant = rf.DefaultConstant()
    doppler = rf.SolarDopplerShiftPolynomial(rf_t, lat, solar_zen, solar_az, elevation, constant)

    hdf_static_input = rf.HdfFile(unit_test_data + "../../../input/common/input/l2_solar_model.h5")
    absorption = rf.SolarAbsorptionTable(hdf_static_input, "Solar/Absorption/Absorption_1")

    param = np.array([8.83596E21,                      
                      -9.48206E20,
                      -1.517E22,
                      1.74114E22,
                      -7.73485E21,
                      1.2313E21])
    param = rf.ArrayWithUnit_double_1(param, rf.Unit("ph / (s * m * m * micron)"))
    continuum = rf.SolarContinuumPolynomial(param)
    spec_effect = []
    for sidx in range(num_spec):
        spec_sp_eff = []
        solar_model = rf.SolarAbsorptionAndContinuum(doppler, absorption, continuum)
        spec_sp_eff.append(solar_model)
        spec_effect.append(spec_sp_eff)
    
    spec_sampling = rf.SimpleFixedSpectrumSampling(wn_starts[0], wn_ends[0], wn_step,
                                                       wn_starts[1], wn_ends[1], wn_step,
                                                       wn_starts[2], wn_ends[2], wn_step);
    
    oss_fname = (unit_test_data + "OSS_training.npz")
    oss_jacobians = ["CO"] * 47

    fm = rf.OSSForwardModel(
        inst,
        swin,
        rt,
        spec_sampling,
        spec_effect,
        oss_fname,
        oss_jacobians
    )
    fm.setup_grid()

    # TODO: This requires setting abscodir to refractor_test_data/framework/absco
    rad = fm.radiance(0).spectral_range.data_ad
    tol = 1e-5
    assert (abs(rad.value[0] - 0.013275) < tol) and (abs(rad.value[-1] - 0.013277) < tol)
    assert abs(rad.jacobian[0,34] - 0.000129) < tol


oss_jacobians_47 = ["CO"] * 47


def oss_parts(sample_low_stream_rt, sample_high_stream_rt, jacobian_ids=None):
    wn_starts = [2324.7, 2324.7, 2324.7]
    wn_ends = [2335.4, 2335.4, 2335.4]
    wn_step = 0.05
    nm = rf.Unit("nm")
    ils = []
    for spec_index in range(3):
        sdom = rf.SpectralDomain(np.arange(wn_starts[spec_index],
                                           wn_ends[spec_index], wn_step), nm)
        ils.append(rf.IdentityIls(rf.SampleGridSpectralDomain(sdom, "BAND7")))
    inst = rf.IlsInstrument(ils)
    swind = np.empty((3, 1, 2))
    swind[:, 0, 0] = wn_starts
    swind[:, 0, 1] = wn_ends
    swin = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(swind, nm))
    cfg = rf.HdfFile(unit_test_data + "lua/example_static_input.h5")
    rt = rf.LsiRt(sample_low_stream_rt, sample_high_stream_rt, cfg)
    rf_t = rf.Time().parse_time(datetime(2006, 9, 14, 12, 27, 22, 1000).isoformat())
    deg = rf.Unit("deg")
    doppler = rf.SolarDopplerShiftPolynomial(
        rf_t, rf.DoubleWithUnit(77.1828918457, deg),
        rf.DoubleWithUnit(74.128288269, deg),
        rf.DoubleWithUnit(167.495071411, deg),
        rf.DoubleWithUnit(416, rf.Unit("m")), rf.DefaultConstant())
    hdf = rf.HdfFile(unit_test_data +
                     "../../../input/common/input/l2_solar_model.h5")
    absorption = rf.SolarAbsorptionTable(hdf, "Solar/Absorption/Absorption_1")
    continuum = rf.SolarContinuumPolynomial(rf.ArrayWithUnit_double_1(
        np.array([8.83596E21, -9.48206E20, -1.517E22, 1.74114E22,
                  -7.73485E21, 1.2313E21]),
        rf.Unit("ph / (s * m * m * micron)")))
    spec_effect = [[rf.SolarAbsorptionAndContinuum(doppler, absorption,
                                                   continuum)]
                   for i in range(3)]
    spec_sampling = rf.SimpleFixedSpectrumSampling(
        wn_starts[0], wn_ends[0], wn_step, wn_starts[1], wn_ends[1], wn_step,
        wn_starts[2], wn_ends[2], wn_step)
    return rf.OSSForwardModel(inst, swin, rt, spec_sampling, spec_effect,
                              unit_test_data + "OSS_training.npz",
                              oss_jacobians_47 if jacobian_ids is None
                              else jacobian_ids)


@pytest.fixture(scope="function")
def oss_fm(sample_low_stream_rt, sample_high_stream_rt):
    return oss_parts(sample_low_stream_rt, sample_high_stream_rt)


# Origin: plan FT5 (A17). F0 step 9, bug 54: oss_forward_model.py
# spectral_domain, radiance and apply_spectrum_corrections test
# "if not self.oss_spectral_grid" to raise "setup_grid needs to be called",
# but the attribute was only made in setup_grid, so before it they raised
# AttributeError.
@pytest.mark.parametrize("call,args", [
    ("spectral_domain", (0,)), ("radiance", (0,)),
    ("apply_spectrum_corrections", (None, 0))])
@require_serialize
def test_oss_director_needs_setup_grid(oss_fm, call, args):
    assert oss_fm.oss_spectral_grid is None
    with pytest.raises(RuntimeError, match=f"setup_grid needs to be called before calling {call}"):
        getattr(oss_fm, call)(*args)


class _ConstantRt(rf.RadiativeTransferImpBase):
    """A radiative transfer with 47 state vector elements that costs nothing"""

    def _v_number_stokes(self):
        return 1

    def _v_number_spectrometer(self):
        return 1

    def reflectance(self, sd, i, skip_jacobian=False):
        n = sd.data.shape[0]
        value = np.full(n, 0.5)
        if not skip_jacobian:
            value = rf.ArrayAd_double_1(value, np.full((n, 47), 2.0))
        return rf.Spectrum(sd, rf.SpectralRange(value, rf.Unit("sr^-1")))

    def stokes(self, sd, i):
        return np.full((sd.data.shape[0], 1), 0.5)

    def stokes_and_jacobian(self, sd, i):
        return rf.ArrayAd_double_2(np.full((sd.data.shape[0], 1), 0.5))


def _constant_oss_fm(*jacobian_ids):
    nm = rf.Unit("nm")
    grid = rf.SampleGridSpectralDomain(rf.SpectralDomain(np.arange(2324.7, 2335.4, 0.05), nm), "BAND7")
    fm = rf.OSSForwardModel(
        rf.IlsInstrument([rf.IdentityIls(grid)]),
        rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(np.array([[[2324.7, 2335.4]]]), nm)), _ConstantRt(),
        rf.SpectrumSamplingFixedSpacing(rf.ArrayWithUnit_double_1(np.array([0.05]), nm)), [[]],
        unit_test_data + "OSS_training.npz", *jacobian_ids)
    fm.setup_grid()
    return fm


# Origin: review pass 1 of 2026-12, P5: without jacobian_ids the Jacobian was
# uninitialized memory
def test_oss_director_needs_jacobian_ids_for_a_jacobian():
    fm = _constant_oss_fm()
    with pytest.raises(RuntimeError, match="jacobian length.*\n47 != 0"):
        fm.radiance(0)
    # No Jacobian asked for: none needed
    without = fm.radiance(0, True).spectral_range.data_ad
    assert without.number_variable == 0
    given = _constant_oss_fm(oss_jacobians_47)
    assert given.radiance(0).spectral_range.data_ad.jacobian.shape == (len(without.value), 47)
    assert given.radiance(0).spectral_range.data == approx(without.value)
