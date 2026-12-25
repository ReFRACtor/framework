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
