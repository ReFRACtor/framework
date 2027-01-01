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


# Origin: plan FT5 (A15). F0 step 9, bug 48: forward_model.py
# FluorescenceEffect.create raised "ParamError", which is not imported in
# forward_model.py (it is param.ParamError), so a channel index beyond
# num_channels was a NameError.
def test_fluorescence_effect_channel_out_of_range(lam):
    with pytest.raises(param.ParamError, match="Channel index 5 exceeds"):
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
# dict is not evaluated until used). The OSS build variant builds the
# object too (test_oss_forward_model_creator_builds, F0 step 2a).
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


# Origin: plan FT5 (A15, A17). F0 step 9, bug 50: forward_model.py
# OssForwardModel.ground_flags assigned emiss_flags and refl_flags only
# inside "if ground in retrieval_components", and returned them
# unconditionally, so a ground that is not retrieved was an
# UnboundLocalError (OSS does allow a fixed ground).
def test_oss_forward_model_creator_ground_flags_not_retrieved(lam):
    gp = rf.GroundLambertianPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 5), "micron"),
        np.full(5, 0.2), rf.StateMappingLinear())
    c = make(creator.forward_model.OssForwardModel, ground=gp)
    emiss, refl = c.ground_flags([])
    assert emiss.dtype == int and refl.dtype == int
    assert len(emiss) == 0 and len(refl) == 0
    # retrieved: the index of each of the reflectance's points (bug 208:
    # was 1 for each)
    emiss, refl = c.ground_flags([gp])
    assert len(emiss) == 0
    assert list(refl) == list(range(5))
    ge = rf.GroundEmissivityPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(700, 2500, 4), "cm^-1"),
        np.full(4, 0.98))
    c = make(creator.forward_model.OssForwardModel, ground=ge)
    emiss, refl = c.ground_flags([ge])
    assert list(emiss) == list(range(4))
    assert len(refl) == 0


# The OSS variant (env/Makefile VARIANT=oss) builds rf.OssForwardModel and
# its test data: the AIRS OSS files under $oss_data_dir, and the input and
# refractor-muses' reference of the C++ OSS tests
# (script/make_oss_reference.py)
oss_airs_dir = os.path.join(os.environ.get("oss_data_dir", ""), "AIRS/2017-07")
require_oss = pytest.mark.skipif(
    not hasattr(rf, "OssMasters")
    or not os.path.exists(os.path.join(oss_airs_dir, "default.dat")),
    reason="needs the OSS build variant (rf.OssMasters) and the AIRS OSS files in $oss_data_dir")


def oss_creator(lam):
    import h5py
    inp = h5py.File(os.path.join(unit_test_dir, "in/oss/oss_airs_input.h5"), "r")
    # framework's order: top of the atmosphere first
    p = inp["pressure"][:][::-1].astype(float) * 100
    pressure = rf.PressureSigma(p, p[-1])
    temp = rf.TemperatureLevel(inp["temperature"][:][::-1].astype(float), pressure)
    absorber = [rf.AbsorberVmrLevel(pressure, inp["vmr_gas"][i, :][::-1].astype(float), g)
                for i, g in enumerate(["H2O", "CO2", "O3", "N2O", "CO", "CH4"])]
    st = rf.SurfaceTemperatureDirect(rf.ArrayWithUnit_double_1(
        np.array([float(inp["skin_temperature"][()])]), "K"))
    ground = rf.GroundEmissivityPiecewise(
        rf.ArrayWithUnit_double_1(inp["surface_grid"][:].astype(float), "cm^-1"),
        inp["emissivity"][:].astype(float))

    def one(name, units):
        return rf.ArrayWithUnit_double_1(np.array([float(inp[name][()])]), units)

    base = "aqua-airs-B1B2B3-unapod-loc-clear-23V-M12.4-v1.0.train"
    c = make(creator.forward_model.OssForwardModel,
             absorber=absorber, pressure=pressure, temperature=temp,
             surface_temperature=st, ground=ground,
             observation_zenith=one("observation_zenith", "deg"),
             solar_zenith=one("solar_zenith", "deg"),
             latitude=one("latitude", "deg"),
             altitude=one("surface_altitude", "m"), lambertian=True,
             sel_file=os.path.join(oss_airs_dir, base + ".sel"),
             od_file=os.path.join(oss_airs_dir, base + ".lut"),
             sol_file=os.path.join(oss_airs_dir, "newkur.dat"),
             fix_file=os.path.join(oss_airs_dir, "default.dat"),
             ch_sel_file="NULL", instrument=lam["instrument"],
             spec_win=lam["spec_win"], spectrum_sampling=lam["spectrum_sampling"])
    return c, temp, absorber, st, ground


# Origin: plan F0 step 2a (DR7), bugs 207 and 210: OssForwardModel's
# creator builds its object (210: the C++ constructor took the absorbers by
# non-const reference, which a python list can't bind to), and the
# retrieval components it receives become the forward model's Jacobian
# columns at framework's level indexes (207: one too high)
@require_oss
def test_oss_forward_model_creator_builds(lam):
    import h5py
    ref = h5py.File(os.path.join(unit_test_dir,
                                 "expected/oss_interface/oss_airs_reference.h5"), "r")
    c, temp, absorber, _, _ = oss_creator(lam)
    fm = c.create()
    assert isinstance(fm, rf.OssForwardModel)
    nlev = temp.pressure_profile().shape[0]
    # the retrieval components arrive after the creation, and set up the grid
    c.receive({"temperature": temp, "H2O": absorber[0]})
    flags = fm.retrieval_flags
    assert list(flags.temp_levels) == list(range(nlev))
    assert list(flags.gas_levels[0]) == list(range(nlev))
    assert all(len(g) == 0 for g in flags.gas_levels[1:])
    s = fm.radiance(0)
    # every OSS channel, in the order of the reference's freq_oss; the
    # reference's clear sky case has every 20th
    rad = s.spectral_range.data_ad
    y = ref["clear/y"][:]
    assert rad.value[0::20] == approx(y, rel=1e-6)
    assert rad.jacobian.shape == (len(ref["freq_oss"]), 2 * nlev)
    xk_temp = ref["clear/xk_temp"][:]
    # OSS's is by the logarithm of the VMR, the forward model's by the VMR (bug 211)
    xk_gas = ref["clear/xk_out_gas"][:]
    vmr = absorber[0].vmr_profile
    for lev in (0, nlev // 2, nlev - 1):
        oss_lev = nlev - 1 - lev
        assert rad.jacobian[0::20, lev] == approx(xk_temp[:, oss_lev], rel=1e-5, abs=1e-12)
        assert rad.jacobian[0::20, nlev + lev] == approx(xk_gas[0, :, oss_lev] / vmr[lev], rel=1e-5, abs=1e-12 / vmr[lev])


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


# Origin: review pass 1 of 2026-12, P23: a full range given from high to low
# held no microwindow
def test_micro_window_ranges_descending():
    full = np.array([[0.75, 0.78], [1.59, 1.63]])
    mw = rf.ArrayWithUnit_double_2(np.array([[0.76, 0.77], [1.6, 1.62]]), "micron")
    up, down = (build(creator.forward_model.MicroWindowRanges, micro_windows=mw,
                      full_ranges=rf.ArrayWithUnit_double_2(f, "micron")).range_array.value
                for f in (full, full[:, ::-1].copy()))
    assert down == approx(up)
    with pytest.raises(param.ParamError, match="Could not find channel"):
        build(creator.forward_model.MicroWindowRanges, micro_windows=mw,
              full_ranges=rf.ArrayWithUnit_double_2(full[:1], "micron"))


# Origin: review pass 1 of 2026-12, P23: the C++ class has constructors for 1
# and 3 channels, so 2 were SWIG's overload error
@pytest.mark.parametrize("num_channels", [1, 2])
def test_nonuniform_spectrum_sampling_channels(num_channels):
    domain = rf.SpectralDomain(np.linspace(1e4 / 0.77, 1e4 / 0.76, 10), rf.Unit("cm^-1"))

    def sampling():
        return build(creator.forward_model.NonuniformSpectrumSampling, num_channels=num_channels,
                     high_res_spacing=rf.DoubleWithUnit(0.01, "cm^-1"), channel_domains=[domain] * num_channels)
    if num_channels == 1:
        assert isinstance(sampling(), rf.NonuniformSpectrumSampling)
    else:
        with pytest.raises(param.ParamError, match="1 or 3 channels, not 2"):
            sampling()


# Origin: review pass 1 of 2026-12, P23: -1 was the last channel
def test_fluorescence_effect_negative_channel(lam):
    with pytest.raises(param.ParamError, match="Channel index -1 is negative"):
        build(creator.forward_model.FluorescenceEffect, store=lam,
              coefficients=np.array([-1.35039e-09, 0.0016]),
              reference_point=rf.ArrayWithUnit_double_1(np.array([0.757]), "micron"),
              cov_unit=rf.Unit("ph / s / m^2 / micron sr^-1"), which_channels=[-1])


# Origin: review pass 1 of 2026-12, P23: the components were looked up with
# "in", which is false for another Python object of the same C++ object
def test_oss_forward_model_creator_finds_components_by_object():
    ground = rf.GroundLambertianPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 5), "micron"),
        np.full(5, 0.2), rf.StateMappingLinear())
    again = rf.GenericObject.convert_to_most_specific_class(ground)
    assert again is not ground and again.is_same_ptr(ground)
    c = make(creator.forward_model.OssForwardModel, ground=ground)
    assert len(c.ground_flags([again])[1]) == 5
    other = rf.GroundLambertianPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 5), "micron"),
        np.full(5, 0.2), rf.StateMappingLinear())
    assert len(c.ground_flags([other])[1]) == 0


# Origin: bug hunt round 1, bug list row 332: an index out of range read
# beyond the end of the C++ vectors
def test_spectrum_effect_bad_index(sample_forward_model):
    fm = sample_forward_model
    nchan = fm.speceff_size
    neff = fm.speceff_size2(0)
    for i in (-1, nchan):
        with pytest.raises(RuntimeError, match="Out of range error"):
            fm.speceff_size2(i)
        with pytest.raises(RuntimeError, match="Out of range error"):
            fm.speceff_val(i, 0)
    for j in (-1, neff):
        with pytest.raises(RuntimeError, match="Out of range error"):
            fm.speceff_val(0, j)
