from test_support import *
from test_support.creator_support import *

sigma_a = np.array([0.0, 0.0, 0.0, 0.0])
sigma_b = np.array([0.0, 0.3, 0.6, 1.0])


# Origin: plan FT5 (A15)
def test_pressure_sigma():
    p = build(creator.atmosphere.PressureSigma, surface_pressure=1000.0,
              a_coeff=sigma_a, b_coeff=sigma_b)
    assert isinstance(p, rf.PressureSigma)
    assert p.surface_pressure_value == approx(1000.0)
    assert p.number_level == 4


# Origin: plan FT5 (A15, A16): surface_pressure must be a float
def test_pressure_sigma_bad_input():
    with pytest.raises(param.ParamError):
        build(creator.atmosphere.PressureSigma, surface_pressure=1000,
              a_coeff=sigma_a, b_coeff=sigma_b)
    with pytest.raises(param.ParamError):
        build(creator.atmosphere.PressureSigma, surface_pressure=1000.0,
              a_coeff=np.zeros((2, 2)), b_coeff=sigma_b)


# Origin: plan FT5 (A15)
def test_pressure_grid():
    p = build(creator.atmosphere.PressureGrid, surface_pressure=1000.0,
              pressure_levels=np.array([100.0, 500.0, 1000.0]))
    assert isinstance(p, rf.Pressure)
    assert p.surface_pressure_value == approx(1000.0)
    assert p.pressure_grid().value.value[1] == approx(500.0)


# Origin: plan FT5 (A15)
def test_temperature_met(lam):
    t = build(creator.atmosphere.TemperatureMet, met=lam["met"],
              pressure=lam["pressure"], offset=1.5)
    assert isinstance(t, rf.TemperatureMet)
    assert t.temperature_offset == approx(1.5)


# Origin: plan FT5 (A15)
def test_temperature_level(lam):
    prof = np.linspace(220.0, 290.0, lam["pressure"].max_number_level)
    t = build(creator.atmosphere.TemperatureLevel,
              temperature_profile=prof, pressure=lam["pressure"])
    assert isinstance(t, rf.TemperatureLevel)
    assert t.temperature_grid(lam["pressure"]).value.value[0] == approx(220.0)


# Origin: plan FT5 (A15)
def test_temperature_level_offset(lam):
    prof = np.linspace(220.0, 290.0, lam["pressure"].max_number_level)
    t = build(creator.atmosphere.TemperatureLevelOffset,
              temperature_profile=prof, pressure=lam["pressure"],
              offset=2.0)
    assert isinstance(t, rf.TemperatureLevelOffset)
    assert t.temperature_offset == approx(2.0)


# Origin: plan FT5 (A15)
def test_surface_temperature():
    st = build(creator.atmosphere.SurfaceTemperature,
               surface_temperature=rf.ArrayWithUnit_double_1(
                   np.array([300.0, 301.0]), "K"))
    assert isinstance(st, rf.SurfaceTemperatureDirect)
    assert isinstance(st, rf.SurfaceTemperature)


# Origin: plan FT5 (A15)
def test_altitude_hydrostatic(lam):
    a = build(creator.atmosphere.AltitudeHydrostatic, store=lam,
              latitude=lam["latitude"], surface_height=lam["surface_height"],
              pressure=lam["pressure"], temperature=lam["temperature"])
    assert len(a) == 3
    assert isinstance(a[0], rf.AltitudeHydrostatic)
    alt = a[0].altitude(rf.AutoDerivativeWithUnitDouble(
        rf.AutoDerivativeDouble(lam["pressure"].surface_pressure_value),
        "Pa"))
    # the lowest level is at the surface height
    assert alt.value.value == approx(lam["surface_height"].value[0], abs=1)


# Origin: plan FT5 (A15): one altitude per channel
def test_altitude_hydrostatic_channel_count(lam):
    a = build(creator.atmosphere.AltitudeHydrostatic, store=lam,
              latitude=lam["latitude"], surface_height=lam["surface_height"],
              pressure=lam["pressure"], temperature=lam["temperature"],
              num_channels=2)
    assert len(a) == 2


# Origin: plan FT5 (A15)
def test_constant_for_all_levels(lam):
    v = build(creator.atmosphere.ConstantForAllLevels,
              pressure=lam["pressure"], value=0.21)
    assert v.shape == (lam["pressure"].max_number_level,)
    assert v == approx(0.21)


# Origin: plan FT5 (A15)
def test_relative_humidity(lam):
    r = build(creator.atmosphere.RelativeHumidity, pressure=lam["pressure"],
              temperature=lam["temperature"], absorber=lam["absorber"])
    assert isinstance(r, rf.RelativeHumidity)


# Origin: plan FT5 (A15)
def test_atmosphere_creator_components(lam):
    # Every component given
    c = make(creator.atmosphere.AtmosphereCreator, store=lam,
             pressure=lam["pressure"], temperature=lam["temperature"],
             altitude=lam["altitude"], absorber=lam["absorber"],
             relative_humidity=lam["relative_humidity"],
             ground=lam["ground"], aerosol=lam["aerosol"],
             rayleigh=rf.RayleighBodhaine(lam["pressure"], lam["altitude"],
                                          lam["constants"]),
             constants=lam["constants"])
    a = c.create()
    assert isinstance(a, rf.AtmosphereStandard)
    assert a.ground is not None
    assert a.aerosol is not None
    assert isinstance(a.rayleigh, rf.RayleighBodhaine)
    # and it saved them into the common store
    assert c.common_store["ground"] is lam["ground"]


# Origin: plan FT5 (A15, A16): without ground or aerosol, with the
# backwards compatible Rayleigh
@pytest.mark.parametrize("have_ground,have_aerosol",
                         [(False, False), (True, False), (False, True)])
def test_atmosphere_creator_optional_parts(lam, have_ground, have_aerosol):
    cfg = dict(pressure=lam["pressure"], temperature=lam["temperature"],
               altitude=lam["altitude"], absorber=lam["absorber"],
               relative_humidity=lam["relative_humidity"],
               constants=lam["constants"])
    if have_ground:
        cfg["ground"] = lam["ground"]
    if have_aerosol:
        cfg["aerosol"] = lam["aerosol"]
    with pytest.warns(UserWarning, match="RayleighYoung"):
        a = build(creator.atmosphere.AtmosphereCreator, **cfg)
    assert isinstance(a, rf.AtmosphereStandard)
    assert isinstance(a.rayleigh, rf.RayleighYoung)
    assert (a.ground is not None) == have_ground
    assert (a.aerosol is not None) == have_aerosol


# Origin: plan FT5 (A15, A16): ground and surface temperature together
def test_atmosphere_creator_surface_temperature(lam):
    st = rf.SurfaceTemperatureDirect(rf.ArrayWithUnit_double_1(
        np.array([300.0] * 3), "K"))
    cfg = dict(pressure=lam["pressure"], temperature=lam["temperature"],
               altitude=lam["altitude"], absorber=lam["absorber"],
               relative_humidity=lam["relative_humidity"],
               constants=lam["constants"], surface_temperature=st)
    with pytest.raises(creator.base.CreatorError):
        build(creator.atmosphere.AtmosphereCreator, **cfg)
    a = build(creator.atmosphere.AtmosphereCreator, ground=lam["ground"],
              **cfg)
    assert a.find_subobject_of_type(rf.SurfaceTemperature) is not None
    a = build(creator.atmosphere.AtmosphereCreator, ground=lam["ground"],
              aerosol=lam["aerosol"], **cfg)
    assert a.find_subobject_of_type(rf.SurfaceTemperature) is not None
    assert a.aerosol is not None


# Origin: plan FT5 (A15)
def test_surface_pressure_from_altitude(lam):
    levels = np.array([100.0, 300.0, 500.0, 700.0, 900.0, 1000.0]) * 100
    temps = np.linspace(220.0, 290.0, 6)
    # Surface height 0 m: the pressure is about the bottom level's;
    # higher up it is lower
    p0 = build(creator.atmosphere.SurfacePressureFromAltitude,
               pressure=levels, temperature_profile=temps,
               surface_height=rf.DoubleWithUnit(0.0, "m"),
               latitude=rf.DoubleWithUnit(30.0, "deg"))
    p1 = build(creator.atmosphere.SurfacePressureFromAltitude,
               pressure=levels, temperature_profile=temps,
               surface_height=rf.ArrayWithUnit_double_1(np.array([1000.0]),
                                                        "m"),
               latitude=rf.ArrayWithUnit_double_1(np.array([30.0]), "deg"))
    assert levels[-1] * 0.95 < p0 <= levels[-1] * 1.0001
    assert p1 < p0


# Origin: plan FT5 (A15). Bug 26: atmosphere.py:244 calls
# rf.array_ad.np_to_array_ad, which does not exist. The creator builds
# (the altitude grid is made when the function it returns is called).
def test_atmosphere_dict_creator_builds(lam):
    d = build(creator.atmosphere.AtmosphereDictCreator, store=lam,
              pressure=lam["pressure"], temperature=lam["temperature"],
              absorber=[], altitude=lam["altitude"],
              ground=lam["ground"], aerosol=lam["aerosol"])
    assert isinstance(d, creator.base.ConfigDict)
    assert d["pressure"] is lam["pressure"]
    assert d["ground"] is lam["ground"]
    assert d["surface_temperature"] is None
    assert callable(d["alt_grid"])


# Origin: plan FT5 (A15). F0 step 9, bug 26: the alt_grid function called
# rf.array_ad.np_to_array_ad, which does not exist (AttributeError). The grid
# is the altitude at each pressure level.
def test_atmosphere_dict_creator_alt_grid(lam):
    d = build(creator.atmosphere.AtmosphereDictCreator, store=lam,
              pressure=lam["pressure"], temperature=lam["temperature"],
              absorber=[], altitude=lam["altitude"])
    g = d["alt_grid"](0)
    pgrid = lam["pressure"].pressure_grid()
    assert g.value.rows == lam["pressure"].max_number_level
    alt = lam["altitude"][0]
    alts = [alt.altitude(rf.AutoDerivativeWithUnitDouble(pgrid.value[i], pgrid.units))
            for i in range(pgrid.value.rows)]
    expect = [a.value.value for a in alts]
    assert g.value.value == approx(np.array(expect))
    assert g.units.name == alts[0].units.name
    # the grid of the surface level is not the one of the top
    assert expect[0] != approx(expect[-1])


# Origin: plan FT9 step 5: the pressure given as a Pressure object, not as
# levels, gives the same surface pressure
def test_surface_pressure_from_altitude_with_a_pressure_object(lam):
    levels = np.array([100.0, 300.0, 500.0, 700.0, 900.0, 1000.0]) * 100
    temps = np.linspace(220.0, 290.0, 6)
    kw = dict(temperature_profile=temps,
              surface_height=rf.DoubleWithUnit(500.0, "m"),
              latitude=rf.DoubleWithUnit(30.0, "deg"))
    from_levels = build(creator.atmosphere.SurfacePressureFromAltitude,
                        pressure=levels, **kw)
    from_object = build(creator.atmosphere.SurfacePressureFromAltitude,
                        pressure=rf.PressureSigma(levels, levels[-1]), **kw)
    assert from_object == approx(from_levels)


# Origin: F0 step 9, bug 26 (a sibling in the same function): the grid was
# cached once for whichever sensor asked first, so every other sensor got
# that sensor's grid. Each sensor's grid is its own altitude's.
def test_atmosphere_dict_creator_alt_grid_per_sensor(lam):
    d = build(creator.atmosphere.AtmosphereDictCreator, store=lam,
              pressure=lam["pressure"], temperature=lam["temperature"],
              absorber=[], altitude=lam["altitude"])
    pgrid = lam["pressure"].pressure_grid()
    grids = [d["alt_grid"](i).value.value.copy() for i in range(3)]
    for i in range(3):
        alt = lam["altitude"][i]
        expect = [alt.altitude(rf.AutoDerivativeWithUnitDouble(
            pgrid.value[j], pgrid.units)).value.value
            for j in range(pgrid.value.rows)]
        assert grids[i] == approx(np.array(expect), rel=1e-12)
    # the sensors' latitudes differ, so do their grids
    assert not np.array_equal(grids[0], grids[2])


def _pressure_block():
    return {"creator": creator.atmosphere.PressureSigma, "surface_pressure": 1e5,
            "a_coeff": np.zeros(5), "b_coeff": np.linspace(0.2, 1.0, 5)}


def _temperature_block(**kw):
    return {"creator": creator.atmosphere.TemperatureLevel, "temperature_profile": np.linspace(220.0, 290.0, 5), **kw}


# Origin: review pass 1 of 2026-12, P9: alt_grid made a second pressure and
# altitude, which don't follow the state, and kept the first grid
def test_atmosphere_dict_creator_alt_grid_follows_the_pressure(lam):
    # Not pure sigma levels: their altitudes don't depend on the surface
    # pressure, as the temperature belongs to the levels
    hybrid = {**_pressure_block(), "a_coeff": np.array([5e3, 4e3, 2e3, 1e3, 0.0])}
    d = build(creator.atmosphere.AtmosphereDictCreator, pressure=hybrid,
              temperature=_temperature_block(), absorber=[],
              altitude={"creator": creator.atmosphere.AltitudeHydrostatic, "latitude": lam["latitude"],
                        "surface_height": lam["surface_height"], "num_channels": 3})

    def expect():
        grid = d["pressure"].pressure_grid()
        return [d["altitude"][0].altitude(rf.AutoDerivativeWithUnitDouble(p, grid.units)).value.value
                for p in grid.value]
    first = d["alt_grid"](0).value.value.copy()
    assert first == approx(expect())
    # as an update of the state vector does
    sv = rf.StateVector()
    sv.add_observer(d["pressure"])
    sv.update_state(np.array([9e4]))
    assert d["alt_grid"](0).value.value == approx(expect())
    assert d["alt_grid"](0).value.value[0] != approx(first[0])


# Origin: review pass 1 of 2026-12, P9: a pressure and a temperature were made
# for each channel
def test_altitude_hydrostatic_makes_its_parts_once(lam):
    made = []

    def make_pressure(**kwargs):
        made.append("pressure")
        return rf.PressureSigma(np.zeros(5), np.linspace(0.2, 1.0, 5), 1e5)

    def make_temperature(**kwargs):
        made.append("temperature")
        return rf.TemperatureLevel(np.linspace(220.0, 290.0, 5), make_pressure.pressure)

    make_pressure.pressure = rf.PressureSigma(np.zeros(5), np.linspace(0.2, 1.0, 5), 1e5)
    a = build(creator.atmosphere.AltitudeHydrostatic, latitude=lam["latitude"],
              surface_height=lam["surface_height"], pressure=make_pressure, temperature=make_temperature,
              num_channels=3)
    assert len(a) == 3
    assert made == ["pressure", "temperature"]


# Origin: review pass 1 of 2026-12, P23: the common store had None for the
# Rayleigh the creator makes itself
def test_atmosphere_creator_stores_its_default_rayleigh(lam):
    store = {k: v for k, v in lam.items() if k != "rayleigh"}
    c = make(creator.atmosphere.AtmosphereCreator, store=store)
    assert c.create().rayleigh.is_same_ptr(c.common_store["rayleigh"])
