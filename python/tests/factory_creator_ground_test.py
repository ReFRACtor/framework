import pytest

pytest.importorskip("h5py")

import h5py

from test_support import *
from test_support.creator_support import *

static_input_file = os.path.join(unit_test_dir, "lua/example_static_input.h5")


def static_value(name):
    with h5py.File(static_input_file, "r") as f:
        return np.array(f[name][:])


def band_ref(n=3):
    return rf.ArrayWithUnit_double_1(np.array([0.77, 1.615, 2.06])[:n],
                                     "micron")


def sample_signal(lam):
    # Per channel signal and the solar values for the albedo and the BRDF
    # weight creators
    return dict(
        signal_level=rf.ArrayWithUnit_double_1(np.array([1e19] * 3),
                                               "W / m^2"),
        solar_zenith=lam["solar_zenith"],
        solar_strength=np.array([4.87e21, 2.096e21, 1.15e21]),
        solar_distance=rf.ArrayWithUnit_double_1(
            np.array([1.0] * 3), rf.Unit("AU", 149597870691 * rf.Unit("m"))),
        stokes_coefficient=np.array([[1.0, 0, 0, 0]] * 3),
        num_channels=3)


# Origin: plan FT5 (A15). The units are tested in factory_creator_test.py
# (bug list row 36); here the polynomial degree and the checks.
def test_albedo_from_signal_level(lam):
    cfg = sample_signal(lam)
    a = build(creator.ground.AlbedoFromSignalLevel, **cfg)
    assert a.shape == (3, 2)
    assert np.all(a[:, 0] > 0)
    assert np.all(a[:, 1] == 0)
    a2 = build(creator.ground.AlbedoFromSignalLevel, polynomial_degree=2,
               **cfg)
    assert a2.shape == (3, 3)
    assert a2[:, 0] == approx(a[:, 0])
    # A brighter signal is a higher albedo
    cfg["signal_level"] = rf.ArrayWithUnit_double_1(np.array([2e19] * 3),
                                                    "W / m^2")
    assert build(creator.ground.AlbedoFromSignalLevel, **cfg)[:, 0] == approx(
        2 * a[:, 0])
    cfg["stokes_coefficient"] = np.zeros(4)
    with pytest.raises(param.ParamError):
        build(creator.ground.AlbedoFromSignalLevel, **cfg)


# Origin: plan FT5 (A15)
def test_ground_lambertian(lam):
    poly = np.array([[0.1, 0.0], [0.2, 0.0], [0.3, 0.0]])
    g = build(creator.ground.GroundLambertian, polynomial_coeffs=poly,
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]))
    assert isinstance(g, rf.GroundLambertian)
    assert g.number_spectrometer() == 3
    assert g.surface_parameter(13000.0, 0).value[0] == approx(0.1)
    assert g.surface_parameter(6000.0, 2).value[0] == approx(0.3)
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.observer_claimed_size == 6


# Origin: plan FT5 (A15, A16): which_retrieved selects state elements
def test_ground_lambertian_which_retrieved(lam):
    poly = np.array([[0.1, 0.0], [0.2, 0.0], [0.3, 0.0]])
    which = np.array([[1, 0], [0, 0], [1, 1]])
    g = build(creator.ground.GroundLambertian, polynomial_coeffs=poly,
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]),
              which_retrieved=which)
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.observer_claimed_size == 3
    with pytest.raises(param.ParamError):
        build(creator.ground.GroundLambertian, polynomial_coeffs=poly[0],
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]))


# Origin: plan FT5 (A15). GroundRossLi has tests of its own in
# ground_ross_li_test.py; here only that the creator builds it.
def test_ground_ross_li(lam):
    g = build(creator.ground.GroundRossLi,
              kernel_weights=np.array([[0.04, 0.02, 0.01]] * 3),
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]), scaled=True)
    assert isinstance(g, rf.GroundRossLi)
    assert g.scaled is True


# Origin: plan FT5 (A15)
def test_ground_emissivity_polynomial(lam):
    g = build(creator.ground.GroundEmissivityPolynomial,
              polynomial_coeffs=np.array([[0.9, 0.0]] * 3),
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]))
    assert isinstance(g, rf.GroundEmissivityPolynomial)
    assert g.number_spectrometer() == 3


# Origin: plan FT5 (A15)
def test_brdf_indexes():
    soil = creator.ground.BrdfIndexes(creator.ground.BrdfTypeOption.soil)
    veg = creator.ground.BrdfIndexes(1)
    assert soil.brdf_class is rf.GroundBrdfSoil
    assert veg.brdf_class is rf.GroundBrdfVeg
    assert len(soil.kernel_indexes) == 5
    assert soil.weight_offset_index == rf.GroundBrdfSoil.BRDF_WEIGHT_INTERCEPT_INDEX
    assert soil.weight_slope_index == rf.GroundBrdfSoil.BRDF_WEIGHT_SLOPE_INDEX
    with pytest.raises(param.ParamError, match="Unknown BRDF"):
        creator.ground.BrdfIndexes(5)


# Origin: plan FT5 (A15). F0 step 9, bug 43: ground.py
# BrdfIndexes.weight_indexes was a classmethod (cls, brdf_type) whose body
# used "self", so any call raised NameError.
def test_brdf_indexes_weight_indexes():
    for brdf_type, cls in ((0, rf.GroundBrdfSoil),
                           (creator.ground.BrdfTypeOption.vegetation,
                            rf.GroundBrdfVeg)):
        assert creator.ground.BrdfIndexes.weight_indexes(brdf_type) == \
            (cls.BRDF_WEIGHT_INTERCEPT_INDEX, cls.BRDF_WEIGHT_SLOPE_INDEX)
    with pytest.raises(param.ParamError, match="Unknown BRDF"):
        creator.ground.BrdfIndexes.weight_indexes(5)


# Origin: plan FT5 (A15)
@pytest.mark.parametrize("brdf_type,cls", [
    (creator.ground.BrdfTypeOption.soil, rf.GroundBrdfSoil),
    (creator.ground.BrdfTypeOption.vegetation, rf.GroundBrdfVeg),
    (0, rf.GroundBrdfSoil), (1, rf.GroundBrdfVeg)])
def test_ground_brdf(lam, brdf_type, cls):
    g = build(creator.ground.GroundBrdf,
              brdf_parameters=static_value("/Ground/Brdf/a_priori"),
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]),
              brdf_type=brdf_type)
    assert type(g) is cls
    # Only the weight offset and slope are retrieved by default
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.observer_claimed_size == 6


# Origin: plan FT5 (A16): retrieve_kernel_params retrieves all 7 per band
# and an unknown BRDF type is an error
def test_ground_brdf_options(lam):
    cfg = dict(brdf_parameters=static_value("/Ground/Brdf/a_priori"),
               band_reference=lam["band_reference"],
               desc_band_name=list(lam["desc_band_name"]))
    g = build(creator.ground.GroundBrdf, retrieve_kernel_params=True, **cfg)
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.observer_claimed_size == 21
    with pytest.raises(param.ParamError, match="Unknown BRDF"):
        build(creator.ground.GroundBrdf, brdf_type=7, **cfg)
    with pytest.raises(param.ParamError):
        build(creator.ground.GroundBrdf, brdf_type="soil", **cfg)


# Origin: plan FT5 (A15)
@pytest.mark.parametrize("cls,rf_cls", [
    (creator.ground.BrdfWeightFromSignalVeg, rf.GroundBrdfVeg),
    (creator.ground.BrdfWeightFromSignalSoil, rf.GroundBrdfSoil)])
def test_brdf_weight_from_signal(lam, cls, rf_cls):
    params = static_value("/Ground/Brdf/a_priori")
    before = params.copy()
    w = build(cls, brdf_parameters=params,
              sounding_zenith=lam["observation_zenith"],
              relative_azimuth=lam["relative_azimuth"],
              **sample_signal(lam))
    assert w.shape == params.shape
    # Only the weight offset is changed, and the input is not
    off = rf_cls.BRDF_WEIGHT_INTERCEPT_INDEX
    assert w[:, off] != approx(before[:, off])
    other = [i for i in range(7) if i != off]
    assert w[:, other] == approx(before[:, other])
    assert params == approx(before)


# Origin: plan FT5 (A15)
def test_brdf_weight_from_signal_base_is_abstract(lam):
    with pytest.raises(NotImplementedError):
        build(creator.ground.BrdfWeightFromSignalBase,
              brdf_parameters=static_value("/Ground/Brdf/a_priori"),
              sounding_zenith=lam["observation_zenith"],
              relative_azimuth=lam["relative_azimuth"],
              **sample_signal(lam))


# Origin: plan FT5 (A15)
@pytest.mark.parametrize("brdf_type,cls", [(0, rf.GroundBrdfSoil),
                                           (1, rf.GroundBrdfVeg)])
def test_brdf_weight_from_continuum(lam, brdf_type, cls):
    params = static_value("/Ground/Brdf/a_priori")
    cont = np.array([[0.2, 0.0], [0.3, 0.0], [0.25, 0.0]])
    w = build(creator.ground.BrdfWeightFromContinuum,
              solar_zenith=lam["solar_zenith"],
              observation_zenith=lam["observation_zenith"],
              relative_azimuth=lam["relative_azimuth"],
              continuum_albedo=cont, brdf_parameters=params.copy(),
              brdf_type=brdf_type, num_channels=3)
    assert w.shape == params.shape
    # The BRDF built from the weights has about the continuum albedo
    off = cls.BRDF_WEIGHT_INTERCEPT_INDEX
    assert np.all(w[:, off] != params[:, off])
    with pytest.raises(param.ParamError, match="Unknown BRDF"):
        build(creator.ground.BrdfWeightFromContinuum,
              solar_zenith=lam["solar_zenith"],
              observation_zenith=lam["observation_zenith"],
              relative_azimuth=lam["relative_azimuth"],
              continuum_albedo=cont, brdf_parameters=params.copy(),
              brdf_type=9, num_channels=3)


# Origin: plan FT5 (A15)
def test_ground_coxmunk(lam):
    g = build(creator.ground.GroundCoxmunk, windspeed=5.0,
              refractive_index=static_value("/Ground/Refractive_Index/a_priori"))
    assert isinstance(g, rf.GroundCoxmunk)
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.observer_claimed_size == 1
    g = build(creator.ground.GroundCoxmunk, windspeed=5.0,
              windspeed_retrieved=False,
              refractive_index=static_value("/Ground/Refractive_Index/a_priori"))
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.observer_claimed_size == 0


# Origin: plan FT5 (A15, A16): with albedo coefficients a Lambertian part
# is added
def test_ground_coxmunk_plus_lambertian(lam):
    g = build(creator.ground.GroundCoxmunk, windspeed=5.0,
              refractive_index=static_value("/Ground/Refractive_Index/a_priori"),
              albedo_coeffs=static_value("/Ground/Coxmunk_Albedo/a_priori"),
              band_reference=lam["band_reference"],
              desc_band_name=list(lam["desc_band_name"]))
    assert isinstance(g, rf.GroundCoxmunkPlusLambertian)
    with pytest.raises(param.ParamError):
        build(creator.ground.GroundCoxmunk, windspeed=5, refractive_index=
              static_value("/Ground/Refractive_Index/a_priori"))


# Origin: plan FT5 (A15)
def test_ground_piecewise_retrieved_indexes(lam):
    # A grid that covers the channels' windows
    grid = rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 40), "micron")
    c = make(creator.ground.GroundLambertianPiecewise, grid=grid,
             spec_win=lam["spec_win"], albedo=np.full(40, 0.2))
    idx = c.retrieved_indexes(np.full(40, 0.2))
    assert idx.dtype == int
    assert len(idx) > 0 and idx.max() < 40


# Origin: plan FT5 (A15)
@pytest.mark.parametrize("cls,name,rf_cls", [
    (creator.ground.GroundLambertianPiecewise, "albedo",
     rf.GroundLambertianPiecewise),
    (creator.ground.GroundEmissivityPiecewise, "emissivity",
     rf.GroundEmissivityPiecewise)])
def test_ground_piecewise(lam, cls, name, rf_cls):
    grid = rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 40), "micron")
    g = build(cls, grid=grid, spec_win=lam["spec_win"],
              **{name: np.full(40, 0.2)})
    assert isinstance(g, rf_cls)
    # Only the points the windows need are state vector elements
    sv = rf.StateVector()
    sv.add_observer(g)
    assert 0 < sv.observer_claimed_size <= 40


# Origin: plan FT5 (A16). F0 step 9, bug 45: ground.py
# GroundPiecewise.retrieved_indexes raised its "grid is insufficient"
# ParamError only when both bisected indexes were 0, which is not the case
# for a grid that lies wholly below or above a window (the indexes are then
# len(grid)-1 or -1), so the creator silently returned indexes of the wrong
# points (or none).
@pytest.mark.parametrize("lo,hi", [(0.1, 0.2), (3.0, 4.0)])
def test_ground_piecewise_grid_too_short(lam, lo, hi):
    grid = rf.ArrayWithUnit_double_1(np.linspace(lo, hi, 5), "micron")
    with pytest.raises(param.ParamError, match="insufficient"):
        build(creator.ground.GroundLambertianPiecewise, grid=grid,
              spec_win=lam["spec_win"], albedo=np.full(5, 0.2))


# Origin: plan FT5 (A15). A spectral window given in a wavelength unit
# instead of sample indexes. F0 step 9, bug 44: ground.py retrieved_indexes
# converted win_val_1 and win_val_2 (already floats after the first
# ".convert_wave(...).value") a second time, so AttributeError.
# The grid's points are 0.7 + i * 1.4 / 39 microns: each window gets the
# points inside it and the one below it, {1}, {25} and {37, 38}. The same
# windows in wavenumbers (the two ends in the other order once converted)
# get the same points.
@pytest.mark.parametrize("ranges,units", [
    ([[[0.76, 0.77]], [[1.6, 1.62]], [[2.04, 2.07]]], "micron"),
    ([[[1e4 / 0.76, 1e4 / 0.77]], [[1e4 / 1.6, 1e4 / 1.62]],
      [[1e4 / 2.04, 1e4 / 2.07]]], "cm^-1")])
def test_ground_piecewise_wavelength_windows(lam, ranges, units):
    win = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(
        np.array(ranges), units))
    win.dispersion = lam["dispersion"]
    grid = rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 40), "micron")
    c = make(creator.ground.GroundLambertianPiecewise, grid=grid,
             spec_win=win, albedo=np.full(40, 0.2))
    assert sorted(c.retrieved_indexes(np.full(40, 0.2))) == [1, 25, 37, 38]


# Origin: plan FT9 step 5. Windows in sample indexes: an empty one (the same
# index at both ends) adds no point, and a window whose two ends come out in
# the other order in the grid's units (the instrument grid is in
# wavenumbers, the piecewise grid in microns) gets the same points as the
# window of its two ends the right way round.
def test_ground_piecewise_empty_and_reversed_windows(lam):
    grid = rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 40), "micron")

    def indexes(ranges):
        win = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(
            np.array(ranges), "sample_index"))
        win.dispersion = lam["dispersion"]
        c = make(creator.ground.GroundLambertianPiecewise, grid=grid,
                 spec_win=win, albedo=np.full(40, 0.2))
        return c.retrieved_indexes(np.full(40, 0.2))

    both = indexes([[[100.0, 200.0]], [[100.0, 200.0]], [[100.0, 200.0]]])
    with_empty = indexes([[[100.0, 200.0]], [[100.0, 200.0]],
                          [[100.0, 100.0]]])
    flipped = indexes([[[200.0, 100.0]], [[200.0, 100.0]], [[200.0, 100.0]]])
    assert len(both) > 0
    assert set(with_empty) <= set(both)
    np.testing.assert_array_equal(flipped, both)


# Origin: review pass 1 of 2026-12, P8: the angles were taken as degrees in
# any unit, and the weights were written into the caller's array
@pytest.mark.parametrize("brdf_type", [0, 1])
def test_brdf_weight_from_continuum_units_and_input(lam, brdf_type):
    params = static_value("/Ground/Brdf/a_priori")
    before = params.copy()

    def weights(units):
        return build(creator.ground.BrdfWeightFromContinuum,
                     solar_zenith=lam["solar_zenith"].convert(units),
                     observation_zenith=lam["observation_zenith"].convert(units),
                     relative_azimuth=lam["relative_azimuth"].convert(units),
                     continuum_albedo=np.array([[0.2, 0.0], [0.3, 0.0], [0.25, 0.0]]),
                     brdf_parameters=params, brdf_type=brdf_type, num_channels=3)
    in_degrees = weights("deg")
    assert np.array_equal(params, before)
    assert in_degrees is not params
    assert weights("rad") == approx(in_degrees)
