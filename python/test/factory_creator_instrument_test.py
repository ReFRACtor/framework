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
               hdf_band_name=["o2", "weak_co2", "strong_co2"],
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
    assert ils[2].hdf_band_name == "strong_co2"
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
                hwhm=rf.ArrayWithUnit_double_1(np.array([0.1, 0.2, 0.3]),
                                               "cm^-1"),
                hdf_band_name=["o2", "weak_co2", "strong_co2"],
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


# Origin: plan FT5 (A15). bug 46: instrument.py
# EmpiricalOrthogonalFunction.create builds the object in the
# scale_uncertainty=False branch into "eof_obj" and never returns it, so
# the creator returns None.
@pytest.mark.xfail(strict=True,
                   reason="bug 46: EmpiricalOrthogonalFunction "
                   "creator returns None when scale_uncertainty is False")
def test_empirical_orthogonal_function(lam):
    e = build(creator.instrument.EmpiricalOrthogonalFunction,
              scale_factors=np.array([1.0, 1.0, 1.0]), eof_file=eof_file,
              hdf_group="Instrument/EmpiricalOrthogonalFunction",
              sounding_number=0, order=1,
              create_args={"sensor_index": 0, "channel_name": "A-Band"})
    assert isinstance(e, rf.EmpiricalOrthogonalFunction)


# Origin: plan FT5 (A15). bug 47: instrument.py RadianceScaling.create
# calls self.desc_band_name(), which is not a parameter of the creator, so
# every call raises AttributeError (and band_name is not used after).
@pytest.mark.xfail(strict=True, raises=AttributeError,
                   reason="bug 47: RadianceScaling.create calls "
                   "self.desc_band_name, which is not defined")
def test_radiance_scaling(lam):
    r = build(creator.instrument.RadianceScaling,
              scaling_params=np.array([[1.0, 0.0]] * 3),
              band_reference=lam["band_reference"],
              create_args={"sensor_index": 0, "channel_name": "A-Band"})
    assert isinstance(r, rf.RadianceScalingSvFit)
