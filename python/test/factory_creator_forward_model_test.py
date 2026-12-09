from test_support import *
from test_support.creator_support import *


def ranges(units="micron"):
    return rf.ArrayWithUnit_double_3(
        np.array([[[0.76, 0.77]], [[1.6, 1.62]], [[2.04, 2.07]]]), units)


# Origin: plan FT5 (A15)
def test_spectral_window_range(lam):
    w = build(creator.forward_model.SpectralWindowRange,
              window_ranges=ranges())
    assert isinstance(w, rf.SpectralWindowRange)
    assert w.number_spectrometer == 3
    assert w.range_array.value.shape == (3, 1, 2)
    # An optional mask of bad samples per channel
    w = build(creator.forward_model.SpectralWindowRange,
              window_ranges=ranges("sample_index"),
              bad_sample_mask=np.zeros((3, 10), dtype=bool))
    assert isinstance(w, rf.SpectralWindowRange)
    with pytest.raises(param.ParamError):
        build(creator.forward_model.SpectralWindowRange,
              window_ranges=ranges().value)


# Origin: plan FT5 (A15): microwindows are mapped to the channel that holds
# them and padded to the same number per channel
def test_micro_window_ranges():
    full = rf.ArrayWithUnit_double_2(
        np.array([[0.75, 0.78], [1.59, 1.63], [2.03, 2.08]]), "micron")
    mw = rf.ArrayWithUnit_double_2(
        np.array([[0.76, 0.77], [0.765, 0.775], [2.04, 2.07]]), "micron")
    w = build(creator.forward_model.MicroWindowRanges, full_ranges=full,
              micro_windows=mw)
    assert isinstance(w, rf.SpectralWindowRange)
    r = w.range_array.value
    assert r.shape == (3, 2, 2)
    assert r[0, 1] == approx([0.765, 0.775])
    # the channel with one microwindow has an empty second one
    assert r[2, 1] == approx([0.0, 0.0])
    # without microwindows, the full ranges
    w = build(creator.forward_model.MicroWindowRanges, full_ranges=full)
    assert w.range_array.value.shape == (3, 1, 2)
    assert w.range_array.value[1, 0] == approx([1.59, 1.63])


# Origin: plan FT5 (A16): a microwindow that no channel holds
def test_micro_window_ranges_unmatched():
    full = rf.ArrayWithUnit_double_2(np.array([[0.75, 0.78]]), "micron")
    mw = rf.ArrayWithUnit_double_2(np.array([[0.9, 0.95]]), "micron")
    with pytest.raises(Exception, match="Could not find channel"):
        build(creator.forward_model.MicroWindowRanges, full_ranges=full,
              micro_windows=mw)


@pytest.mark.parametrize("cls,rf_cls", [
    (creator.forward_model.FixedSpacingSpectrumSampling,
     rf.SpectrumSamplingFixedSpacing),
    (creator.forward_model.UniformSpectrumSampling,
     rf.UniformSpectrumSampling)])
# Origin: plan FT5 (A15, A16): the spacing as one value or one per channel,
# and the channel count check
def test_spectrum_sampling(cls, rf_cls):
    s = build(cls, high_res_spacing=rf.DoubleWithUnit(0.01, "cm^-1"),
              num_channels=3)
    assert isinstance(s, rf_cls)
    assert isinstance(s, rf.SpectrumSampling)
    assert s.number_spectrometer == 3
    s = build(cls, high_res_spacing=rf.ArrayWithUnit_double_1(
        np.array([0.01, 0.02, 0.03]), "cm^-1"), num_channels=3)
    assert s.number_spectrometer == 3
    with pytest.raises(param.ParamError, match="Number of channels"):
        build(cls, high_res_spacing=rf.ArrayWithUnit_double_1(
            np.array([0.01, 0.02]), "cm^-1"), num_channels=3)
    with pytest.raises(param.ParamError):
        build(cls, high_res_spacing=0.01, num_channels=3)


# Origin: plan FT5 (A15)
def test_spacing_helper():
    c = make(creator.forward_model.SpectrumSamplingBase,
             high_res_spacing=rf.DoubleWithUnit(0.5, "cm^-1"),
             num_channels=2)
    sp = c.spacing()
    assert sp.value == approx([0.5, 0.5])
    with pytest.raises(NotImplementedError):
        c.create()


# Origin: plan FT5 (A15, A16)
def test_nonuniform_spectrum_sampling():
    doms = [rf.SpectralDomain(np.linspace(1e4 / 0.77, 1e4 / 0.76, 10),
                              rf.Unit("cm^-1"))] * 3
    s = build(creator.forward_model.NonuniformSpectrumSampling,
              high_res_spacing=rf.DoubleWithUnit(0.01, "cm^-1"),
              num_channels=3, channel_domains=doms)
    assert isinstance(s, rf.NonuniformSpectrumSampling)
    with pytest.raises(param.ParamError, match="Number of channel domains"):
        build(creator.forward_model.NonuniformSpectrumSampling,
              high_res_spacing=rf.DoubleWithUnit(0.01, "cm^-1"),
              num_channels=3, channel_domains=doms[:2])
    with pytest.raises(param.ParamError, match="not a instance"):
        build(creator.forward_model.NonuniformSpectrumSampling,
              high_res_spacing=rf.DoubleWithUnit(0.01, "cm^-1"),
              num_channels=3, channel_domains=[doms[0], doms[1], 5])


# Origin: plan FT5 (A15): the effect names are creators called one after
# another, each given the effects before it, and the result is a list
# per channel of the effects in order
def test_spectrum_effect_list(lam):
    doppler = lambda: build(creator.instrument.InstrumentDoppler,
                            relative_velocity=lam["relative_velocity"],
                            num_channels=3)
    seen = []

    def second(**previous):
        seen.append(sorted(previous))
        return doppler()
    e = build(creator.forward_model.SpectrumEffectList,
              effects=["first", "second"], num_channels=3,
              first=doppler, second=second)
    assert seen == [["first"]]
    assert len(e) == 3
    assert all(len(chan) == 2 for chan in e)
    assert isinstance(e[2][1], rf.InstrumentDoppler)
    # no effects: an empty list per channel
    e = build(creator.forward_model.SpectrumEffectList, effects=[],
              num_channels=3)
    assert e == [[], [], []]


# Origin: plan FT5 (A15). bug 37: an effect that is None for a channel
# (FluorescenceEffect, one channel only) becomes a Python
# SpectrumEffectNone, which C++ does not take as its own.
@pytest.mark.xfail(strict=True,
                   reason="bug 37: SpectrumEffectList puts a Python "
                   "SpectrumEffectNone in the empty channels")
def test_spectrum_effect_list_empty_channel(lam):
    doppler = lambda: build(creator.instrument.InstrumentDoppler,
                            relative_velocity=lam["relative_velocity"],
                            num_channels=3)
    e = build(creator.forward_model.SpectrumEffectList,
              effects=["first", "second"], num_channels=3,
              first=doppler, second=lambda **kw: [None, None, None])
    # (the empty channel should hold a C++ SpectrumEffectNone, which is
    # not a Python subclass)
    assert type(e[0][1]).__module__.startswith("refractor.framework_swig")


# Origin: plan FT5 (A15)
def test_fluorescence_effect(lam):
    f = build(creator.forward_model.FluorescenceEffect,
              coefficients=np.array([1e-3, 0.0]),
              reference_point=lam["band_reference"],
              cov_unit=rf.Unit("W / m^2 / sr / micron"), which_channels=[0],
              atmosphere=lam["atmosphere"],
              observation_zenith=lam["observation_zenith"],
              stokes_coefficient=lam["stokes_coefficient"], num_channels=3)
    assert len(f) == 3
    assert isinstance(f[0], rf.FluorescenceEffect)
    assert f[1] is None and f[2] is None


# Origin: plan FT5 (A15). bug 48: forward_model.py FluorescenceEffect.create
# raises "ParamError", which is not imported in forward_model.py (it is
# param.ParamError), so a channel index beyond num_channels is a NameError.
@pytest.mark.xfail(strict=True, raises=NameError,
                   reason="bug 48: FluorescenceEffect.create uses "
                   "ParamError, which forward_model.py does not import")
def test_fluorescence_effect_channel_out_of_range(lam):
    with pytest.raises(param.ParamError):
        build(creator.forward_model.FluorescenceEffect,
              coefficients=np.array([1e-3, 0.0]),
              reference_point=lam["band_reference"],
              cov_unit=rf.Unit("W / m^2 / sr / micron"), which_channels=[5],
              atmosphere=lam["atmosphere"],
              observation_zenith=lam["observation_zenith"],
              stokes_coefficient=lam["stokes_coefficient"], num_channels=3)


# Origin: plan FT5 (A15)
def test_cloud_3d_effect():
    c = build(creator.forward_model.Cloud3dEffect,
              offset=np.array([0.0, 0.1, 0.2]),
              slope=np.array([1.0, 1.1, 1.2]),
              desc_band_name=["A-Band", "WC-Band", "SC-Band"],
              num_channels=3)
    assert len(c) == 3
    assert isinstance(c[1], rf.Cloud3dEffect)
    assert isinstance(c[1], rf.SpectrumEffect)


# Origin: plan FT5 (A15)
def test_forward_model(lam):
    doppler = build(creator.instrument.InstrumentDoppler,
                    relative_velocity=lam["relative_velocity"],
                    num_channels=3)
    effects = build(creator.forward_model.SpectrumEffectList,
                    effects=["d"], num_channels=3, d=doppler)
    fm = build(creator.forward_model.ForwardModel,
               instrument=lam["instrument"], spec_win=lam["spec_win"],
               radiative_transfer=lam["radiative_transfer"],
               spectrum_sampling=lam["spectrum_sampling"],
               spectrum_effect=effects)
    assert isinstance(fm, rf.StandardForwardModel)
    assert isinstance(fm, rf.ForwardModel)
    assert fm.num_channels == 3
    # setup_grid was called: the grid is there
    assert fm.spectral_grid.number_spectrometer == 3
    assert fm.spectral_grid.low_resolution_grid(0).data.shape[0] > 0


# Origin: plan FT5 (A15): the spectrum effects are checked
def test_forward_model_bad_input(lam):
    with pytest.raises(param.ParamError):
        build(creator.forward_model.ForwardModel,
              instrument=lam["instrument"], spec_win=lam["spec_win"],
              radiative_transfer=lam["radiative_transfer"],
              spectrum_sampling=lam["spectrum_sampling"],
              spectrum_effect=5)


def solar_models(lam):
    d = build(creator.solar_model.SolarDopplerShiftPolynomial,
              time=lam["time"], latitude=lam["latitude"],
              solar_zenith=lam["solar_zenith"],
              solar_azimuth=lam["solar_azimuth"],
              surface_height=lam["surface_height"],
              constants=lam["constants"], num_channels=3)
    a = build(creator.solar_model.SolarAbsorptionTable,
              solar_data_file="${abs_top_srcdir}/input/common/input/l2_solar_model.h5",
              num_channels=3)
    c = build(creator.solar_model.SolarContinuumTable,
              solar_data_file="${abs_top_srcdir}/input/common/input/l2_solar_model.h5",
              num_channels=3)
    return build(creator.solar_model.SolarAbsorptionAndContinuum,
                 doppler=d, absorption=a, continuum=c)


# Origin: plan FT5 (A15)
def test_raman_sioris_effect(lam):
    solar = solar_models(lam)
    e = build(creator.forward_model.RamanSiorisEffect,
              instrument=lam["instrument"], spec_win=lam["spec_win"],
              spectrum_sampling=lam["spectrum_sampling"],
              scale_factors=np.array([1.9, 1.9, 1.9]),
              solar_zenith=lam["solar_zenith"],
              observation_zenith=lam["observation_zenith"],
              relative_azimuth=lam["relative_azimuth"],
              atmosphere=lam["atmosphere"], solar_model=solar,
              num_channels=3)
    assert len(e) == 3
    assert isinstance(e[0], rf.RamanSiorisEffect)
    assert isinstance(e[0], rf.SpectrumEffect)
    # The solar model can come from the keyword of the call, the way
    # SpectrumEffectList passes it from an effect before it
    e = build(creator.forward_model.RamanSiorisEffect,
              instrument=lam["instrument"], spec_win=lam["spec_win"],
              spectrum_sampling=lam["spectrum_sampling"],
              scale_factors=np.array([1.9, 1.9, 1.9]),
              solar_zenith=lam["solar_zenith"],
              observation_zenith=lam["observation_zenith"],
              relative_azimuth=lam["relative_azimuth"],
              atmosphere=lam["atmosphere"], solar_model=lambda **kw: 5,
              num_channels=3, do_upwelling=False,
              create_args={"solar_model": solar})
    assert len(e) == 3


# Origin: plan FT5 (A15, A17): OssForwardModel needs the OSS data files
# (sel, od, sol, fix and ch_sel files) that the framework's repository
# does not have, so only the part of the creator that does not read them
# is tested: its checks of the retrieval components (a creator's config
# dict is not evaluated until used)
def test_oss_forward_model_creator_retrieval_order(lam):
    c = make(creator.forward_model.OssForwardModel)
    # registers to receive the retrieval components for good
    assert c in creator_base.subscribed_observers[
        creator.types.RetrievalComponents]
    assert c.ret_object_order == [rf.Temperature, rf.SurfaceTemperature,
                                  rf.AbsorberVmr, rf.GroundPiecewise]
    st = rf.SurfaceTemperatureDirect(rf.ArrayWithUnit_double_1(
        np.array([300.0] * 3), "K"))
    gp = rf.GroundLambertianPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 5), "micron"),
        np.full(5, 0.2), rf.StateMappingLinear())
    # in order, and a subset, are fine
    c.check_retrieval_order([lam["temperature"], st, gp])
    c.check_retrieval_order([st])
    c.check_retrieval_order([])
    with pytest.raises(param.ParamError, match="wrong order"):
        c.check_retrieval_order([gp, lam["temperature"]])
    # a ground that is not piecewise is not one OSS can retrieve
    with pytest.raises(param.ParamError, match="can not handle"):
        c.check_retrieval_order([lam["ground"]])


# Origin: plan FT5 (A15, A17). bug 50: forward_model.py
# OssForwardModel.ground_flags assigns emiss_flags and refl_flags only
# inside "if ground in retrieval_components", and returns them
# unconditionally, so a ground that is not retrieved is an
# UnboundLocalError (OSS does allow a fixed ground).
@pytest.mark.xfail(strict=True, raises=UnboundLocalError,
                   reason="bug 50: OssForwardModel.ground_flags "
                   "returns unset variables when the ground is not retrieved")
def test_oss_forward_model_creator_ground_flags_not_retrieved(lam):
    gp = rf.GroundLambertianPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 5), "micron"),
        np.full(5, 0.2), rf.StateMappingLinear())
    c = make(creator.forward_model.OssForwardModel, ground=gp)
    emiss, refl = c.ground_flags([])
    assert len(emiss) == 0 and len(refl) == 0


# Origin: plan FT5 (A15, A17): the OSS inputs are checked before any file
# is read
def test_oss_forward_model_creator_checks_inputs(lam):
    with pytest.raises(KeyError):
        build(creator.forward_model.OssForwardModel,
              absorber=[], pressure=lam["pressure"])


# Origin: plan FT9 step 5: the microwindows with a mask of bad samples
def test_micro_window_ranges_with_bad_sample_mask():
    full = rf.ArrayWithUnit_double_2(
        np.array([[0.75, 0.78], [1.59, 1.63], [2.03, 2.08]]), "micron")
    w = build(creator.forward_model.MicroWindowRanges, full_ranges=full,
              bad_sample_mask=np.zeros((3, 10), dtype=bool))
    assert isinstance(w, rf.SpectralWindowRange)
    assert w.range_array.value.shape == (3, 1, 2)
