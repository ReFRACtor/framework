from test_support import *
from test_support.creator_support import *

ils_file = os.path.join(unit_test_dir, "lua/ils_data.h5")
eof_file = os.path.join(unit_test_dir, "in/eof/eof.h5")
bands = ["A-Band", "WC-Band", "SC-Band"]


def ils_arrays():
    import h5py
    with h5py.File(ils_file, "r") as f:
        return (f["/InstrumentData/ils_delta_lambda"][:],
                f["/InstrumentData/ils_relative_response"][:])


def dispersion(lam, spec_win=None):
    return build(creator.instrument.DispersionPolynomial, store=lam,
                 spec_win=spec_win or lam["spec_win"],
                 polynomial_coeffs=lam["spectral_coefficient"],
                 number_samples=np.array([1016, 1016, 1016]),
                 is_one_based=True, desc_band_name=bands, num_channels=3)


def ils_tables(lam, **kw):
    dl, resp = ils_arrays()
    cfg = dict(delta_lambda=dl, response=resp, dispersion=lam["dispersion"],
               desc_band_name=bands, num_channels=3)
    cfg.update(kw)
    return build(creator.instrument.IlsTable, **cfg)


# Origin: plan FT5 (A15)
def test_dispersion_polynomial(lam):
    d = dispersion(lam)
    assert len(d) == 3
    assert all(isinstance(x, rf.DispersionPolynomial) for x in d)
    assert d[0].sub_state_identifier == "dispersion/A-Band"
    assert len(d[0].pixel_grid.data) == 1016
    # one based pixel indexes
    g = d[0].pixel_grid.data
    assert g[0] == approx(lam["dispersion"][0].pixel_grid.data[0])
    # the creator also gives the SpectralWindowRange the dispersion
    c = make(creator.instrument.DispersionPolynomial, store=lam,
             spec_win=lam["spec_win"], polynomial_coeffs=lam["spectral_coefficient"],
             number_samples=np.array([1016, 1016, 1016]), is_one_based=False,
             desc_band_name=bands, num_channels=3)
    zero = c.create()
    assert zero[0].pixel_grid.data[0] != approx(g[0])


# Origin: plan FT5 (A15, A16): the pixel indexes by is_one_based
# (deprecated) or spectral_variable, not both and not neither
def test_dispersion_polynomial_spectral_variable(lam):
    cfg = dict(spec_win=lam["spec_win"],
               polynomial_coeffs=lam["spectral_coefficient"],
               number_samples=np.array([1016, 1016, 1016]),
               desc_band_name=bands, num_channels=3)
    sv = [np.arange(1, 1017)] * 3
    d = build(creator.instrument.DispersionPolynomial, spectral_variable=sv,
              **cfg)
    assert d[1].sub_state_identifier == "dispersion/WC-Band"
    with pytest.raises(param.ParamError, match="required"):
        build(creator.instrument.DispersionPolynomial, **cfg)
    with pytest.raises(param.ParamError, match="same time"):
        build(creator.instrument.DispersionPolynomial, spectral_variable=sv,
              is_one_based=True, **cfg)


# Origin: plan FT5 (A15): the number of parameters retrieved
def test_dispersion_polynomial_num_parameters(lam):
    d = build(creator.instrument.DispersionPolynomial,
              spec_win=lam["spec_win"],
              polynomial_coeffs=lam["spectral_coefficient"],
              number_samples=np.array([1016, 1016, 1016]),
              is_one_based=True, num_parameters=3,
              desc_band_name=bands, num_channels=3)
    sv = rf.StateVector()
    for x in d:
        sv.add_observer(x)
    assert sv.observer_claimed_size == 9


# Origin: plan FT5 (A15)
def test_sample_grid_spectral_domain(lam):
    doms = [rf.SpectralDomain(np.linspace(1e4 / 0.78, 1e4 / 0.76, 5),
                              rf.Unit("cm^-1"))] * 3
    g = build(creator.instrument.SampleGridSpectralDomain, store=lam,
              spec_win=lam["spec_win"], spectral_domains=doms,
              desc_band_name=bands, num_channels=3)
    assert len(g) == 3
    assert isinstance(g[0], rf.SampleGridSpectralDomain)
    assert len(g[0].pixel_grid.data) == 5


# Origin: plan FT5 (A15)
def test_spectral_fit_sample_grid(lam):
    doms = [rf.SpectralDomain(np.linspace(1e4 / 0.78, 1e4 / 0.76, 5),
                              rf.Unit("cm^-1"))] * 3
    g = build(creator.instrument.SpectralFitSampleGridCreator, store=lam,
              spec_win=lam["spec_win"], spectral_domains=doms,
              shift=np.array([0.0, 0.0, 0.0]),
              squeeze=np.array([1.0, 1.0, 1.0]), desc_band_name=bands)
    assert len(g) == 3
    assert isinstance(g[0], rf.SpectralFitSampleGrid)


# Origin: plan FT5 (A15): SampleGridCreator is the base class of those
# above, it puts the grids into a window that takes them
def test_sample_grid_creator_registers_with_windowing(lam):
    win = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(
        np.array([[[1.0, 10.0]], [[1.0, 10.0]], [[1.0, 10.0]]]),
        "sample_index"))
    c = make(creator.instrument.SampleGridCreator, spec_win=win)
    c.register_with_windowing(lam["dispersion"])
    assert len(win.dispersion) == 3
    assert win.dispersion[1].sub_state_identifier == "dispersion/WC-Band"


# Origin: plan FT5 (A15)
def test_ils_table_combined_arrays(lam):
    ils = ils_tables(lam)
    assert len(ils) == 3
    assert isinstance(ils[0], rf.IlsTableLinear)
    assert isinstance(ils[0], rf.IlsFunction)
    assert ils[0].band_name == "A-Band"
    assert ils[2].band_name == "SC-Band"
    assert isinstance(ils_tables(lam, log_space=True)[0], rf.IlsTableLog)


# Origin: plan FT5 (A15, A16): per channel arrays in a list; a mixture of
# the two forms and a missing table are errors
def test_ils_table_per_channel_lists(lam):
    dl, resp = ils_arrays()
    ils = ils_tables(lam, delta_lambda=list(dl), response=list(resp),
                     interpolate=True)
    assert len(ils) == 3
    with pytest.raises(param.ParamError, match="same data type"):
        ils_tables(lam, delta_lambda=list(dl))
    with pytest.raises(KeyError):
        build(creator.instrument.IlsTable, delta_lambda=dl)


# Origin: plan FT5 (A15)
def test_ils_gaussian(lam):
    ils = build(creator.instrument.IlsGaussian,
                two_sigma=rf.ArrayWithUnit_double_1(np.array([0.1, 0.2, 0.3]),
                                                    "cm^-1"),
                desc_band_name=bands, num_channels=3)
    assert len(ils) == 3
    assert isinstance(ils[1], rf.IlsGaussian)
    assert ils[1].band_name() == "WC-Band"


# Origin: plan FT5 (A15)
def test_ils_grating_instrument(lam):
    c = make(creator.instrument.IlsGratingInstrument, store=lam,
             ils_half_width=rf.ArrayWithUnit_double_1(
                 np.array([4.09e-04, 1.08e-03, 1.40e-03]), "um"),
             dispersion=lam["dispersion"], ils_function=ils_tables(lam),
             instrument_correction=[])
    inst = c.create()
    assert isinstance(inst, rf.IlsInstrument)
    assert inst.number_spectrometer() == 3
    # the dispersion is saved in the common store for other creators
    assert c.common_store["dispersion"] is lam["dispersion"]


# Origin: plan FT5 (A15)
def test_instrument_doppler(lam):
    d = build(creator.instrument.InstrumentDoppler,
              relative_velocity=lam["relative_velocity"], num_channels=3)
    assert len(d) == 3
    assert isinstance(d[0], rf.InstrumentDoppler)
    assert isinstance(d[0], rf.SpectrumEffect)
    with pytest.raises(param.ParamError):
        build(creator.instrument.InstrumentDoppler,
              relative_velocity=np.zeros(3), num_channels=3)


# Origin: plan FT5 (A15)
def test_apply_instrument_units():
    a = build(creator.instrument.ApplyInstrumentUnits, units=rf.Unit("W"),
              scale_factor=2.0, create_args={"sensor_index": 0,
                                             "channel_name": "A-Band"})
    assert isinstance(a, rf.ApplyInstrumentUnits)
    assert isinstance(a, rf.InstrumentCorrection)


# Origin: plan FT5 (A15): each named correction is a creator called per
# channel, with the channel's index and name
def test_instrument_correction_list(lam):
    unit_creator = lambda **kw: build(
        creator.instrument.ApplyInstrumentUnits, units=rf.Unit("W"),
        scale_factor=2.0, create_args=kw)
    seen = []

    def per_channel(sensor_index=None, channel_name=None):
        seen.append((sensor_index, channel_name))
        return unit_creator(sensor_index=sensor_index,
                            channel_name=channel_name)
    corr = build(creator.instrument.InstrumentCorrectionList,
                 corrections=["units"], units=per_channel,
                 num_channels=3, desc_band_name=bands)
    assert len(corr) == 3
    assert all(len(c) == 1 and isinstance(c[0], rf.ApplyInstrumentUnits)
               for c in corr)
    assert seen == [(0, "A-Band"), (1, "WC-Band"), (2, "SC-Band")]
    # no corrections: an empty list per channel
    corr = build(creator.instrument.InstrumentCorrectionList,
                 corrections=[], num_channels=3, desc_band_name=bands)
    assert corr == [[], [], []]


# Origin: plan FT5 (A15)
def test_empirical_orthogonal_function_scaled_uncertainty(lam):
    unc = [rf.ArrayWithUnit_double_1(np.ones(2), "W")] * 3
    e = build(creator.instrument.EmpiricalOrthogonalFunction,
              scale_factors=np.array([1.0, 1.0, 1.0]), eof_file=eof_file,
              hdf_group="Instrument/EmpiricalOrthogonalFunction",
              sounding_number=0, order=1, scale_uncertainty=True,
              uncertainty=unc, scale_to_stddev=1e19,
              create_args={"sensor_index": 0, "channel_name": "A-Band"})
    assert isinstance(e, rf.EmpiricalOrthogonalFunction)


# Origin: plan FT5 (A16): scale_uncertainty needs its two companions
def test_empirical_orthogonal_function_errors(lam):
    cfg = dict(scale_factors=np.array([1.0, 1.0, 1.0]), eof_file=eof_file,
               hdf_group="Instrument/EmpiricalOrthogonalFunction",
               sounding_number=0, order=1, scale_uncertainty=True)
    args = {"sensor_index": 0, "channel_name": "A-Band"}
    with pytest.raises(param.ParamError, match="scale_to_stddev"):
        build(creator.instrument.EmpiricalOrthogonalFunction,
              create_args=args, **cfg)
    with pytest.raises(param.ParamError, match="uncertainty"):
        build(creator.instrument.EmpiricalOrthogonalFunction,
              create_args=args, scale_to_stddev=1.0, **cfg)


# Origin: plan FT5 (A15). F0 step 9, bug 46: instrument.py
# EmpiricalOrthogonalFunction.create built the object in the
# scale_uncertainty=False branch into "eof_obj" and never returned it, so
# the creator returned None.
def test_empirical_orthogonal_function(lam):
    e = build(creator.instrument.EmpiricalOrthogonalFunction,
              scale_factors=np.array([1.0, 2.0, 3.0]), eof_file=eof_file,
              hdf_group="Instrument/EmpiricalOrthogonalFunction",
              sounding_number=0, order=1,
              create_args={"sensor_index": 1, "channel_name": "WC-Band"})
    assert isinstance(e, rf.EmpiricalOrthogonalFunction)
    assert e.scale == 2.0
    assert e.order == 1
    assert e.hdf_group_name == "Instrument/EmpiricalOrthogonalFunction"


# Origin: plan FT5 (A15). F0 step 9, bug 47: instrument.py
# RadianceScaling.create called self.desc_band_name(), which is not a
# parameter of the creator, so every call raised AttributeError (and
# band_name was not used after).
def test_radiance_scaling(lam):
    r = build(creator.instrument.RadianceScaling,
              scaling_params=np.array([[1.0, 0.0], [1.1, 0.2], [1.2, 0.3]]),
              band_reference=lam["band_reference"],
              create_args={"sensor_index": 1, "channel_name": "WC-Band"})
    assert isinstance(r, rf.RadianceScalingSvFit)
    assert r.radiance_scaling_coeff == approx([1.1, 0.2])
    assert r.state_vector_name_i(0).startswith("Radiance Scaling WC-Band")


# Origin: review pass 1 of 2026-12, P7: an array of wavenumbers (one row per
# channel) always failed, with "truth value of an array"
def test_ils_table_wavenumber_array(lam):
    dl, resp = ils_arrays()
    wn = np.array([d.pixel_grid.data for d in lam["dispersion"]])
    assert wn.shape == dl.shape[:2]
    by_default = ils_tables(lam)
    for ils in (ils_tables(lam, wavenumber=wn),
                ils_tables(lam, wavenumber=list(wn), delta_lambda=list(dl), response=list(resp))):
        for got, want in zip(ils, by_default, strict=True):
            assert got.wavenumber == approx(want.wavenumber)
            assert got.response == approx(want.response)
    with pytest.raises(param.ParamError, match="same data type"):
        ils_tables(lam, wavenumber=list(wn))
    with pytest.raises(param.ParamError, match="2 dimensions"):
        ils_tables(lam, wavenumber=wn[:, :, np.newaxis])


def _peak(ils, center):
    res = rf.ArrayAd_double_1(1, 0)
    ils.ils(rf.AutoDerivativeDouble(center), np.array([center]), res)
    return res.value[0]


# Origin: review pass 1 of 2026-12, P17: the unit of the width was dropped
def test_ils_gaussian_units(lam):
    def ils(value, units, **kw):
        return build(creator.instrument.IlsGaussian, two_sigma=rf.ArrayWithUnit_double_1(np.array([value]), units),
                     desc_band_name=["A-Band"], num_channels=1, **kw)[0]
    # 1 cm^-1 is 100 m^-1, on the default grid in cm^-1
    want = _peak(ils(1.0, "cm^-1"), 13000.0)
    assert _peak(ils(100.0, "m^-1"), 13000.0) == approx(want)
    # a grid in nm: the width in its unit
    grid = [rf.SampleGridSpectralDomain(rf.SpectralDomain(np.linspace(300.0, 310.0, 5), rf.Unit("nm")), "A-Band")]
    assert _peak(ils(1.0, "nm", dispersion=grid), 305.0) == approx(want)
    assert _peak(ils(1e-3, "micron", dispersion=grid), 305.0) == approx(want)
    # the other kind of unit
    with pytest.raises(param.ParamError, match="can't be converted"):
        ils(1.0, "nm")
    with pytest.raises(param.ParamError, match="can't be converted"):
        ils(1.0, "cm^-1", dispersion=grid)


# Origin: review pass 1 of 2026-12: the width was called hwhm, which it isn't
def test_ils_gaussian_width():
    def make_ils(key):
        return build(creator.instrument.IlsGaussian, desc_band_name=["A-Band"], num_channels=1,
                     **{key: rf.ArrayWithUnit_double_1(np.array([2.0]), "cm^-1")})[0]
    res = rf.ArrayAd_double_1(2, 0)
    make_ils("two_sigma").ils(rf.AutoDerivativeDouble(13000.0), np.array([13000.0, 13001.0]), res)
    # A standard deviation of 1 cm^-1
    assert res.value == approx(np.exp([0, -0.5]) / np.sqrt(2 * np.pi))
    with pytest.raises(param.ParamError, match="no parameter named hwhm.*two_sigma"):
        make_ils("hwhm")


# Origin: review pass 1 of 2026-12, P23: the longer of the lists was cut
def test_ils_grating_instrument_different_lengths(lam):
    def inst(n_width, n_ils):
        return build(creator.instrument.IlsGratingInstrument, store=lam,
                     ils_half_width=rf.ArrayWithUnit_double_1(np.full(n_width, 1e-3), "um"),
                     dispersion=lam["dispersion"], ils_function=ils_tables(lam)[:n_ils], instrument_correction=[])
    for n_width, n_ils in ((2, 3), (3, 2), (4, 3)):
        with pytest.raises(param.ParamError, match="differ"):
            inst(n_width, n_ils)


# Origin: review pass 1 of 2026-12, P23: without the channel, a TypeError
# from the C++ call, or numpy's None index
def test_instrument_corrections_need_the_channel(lam):
    with pytest.raises(param.ParamError, match="sensor_index and channel_name"):
        build(creator.instrument.RadianceScaling, scaling_params=np.ones((3, 2)),
              band_reference=lam["band_reference"])
    with pytest.raises(param.ParamError, match="sensor_index and channel_name"):
        build(creator.instrument.EmpiricalOrthogonalFunction, scale_factors=np.ones(3), eof_file=eof_file,
              hdf_group="Instrument/EmpiricalOrthogonalFunction", sounding_number=0, order=1)
