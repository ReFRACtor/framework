from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_value_from_level1b_kinds(lam):
    l1b = lam["l1b"]
    # ArrayWithUnit field, one value per channel
    lat = build(creator.l1b.ValueFromLevel1b, l1b=l1b, field="latitude")
    assert isinstance(lat, rf.ArrayWithUnit_double_1)
    assert lat.value[0] == approx(l1b.latitude(0).value)
    assert lat.value.shape == (l1b.number_spectrometer(),)
    # A numpy array field
    stokes = build(creator.l1b.ValueFromLevel1b, l1b=l1b,
                   field="stokes_coefficient")
    assert stokes.shape == (3, 4)
    # A list field
    t = build(creator.l1b.ValueFromLevel1b, l1b=l1b, field="time")
    assert len(t) == 3 and isinstance(t[0], rf.Time)
    # A single channel, by sensor_index
    sza = build(creator.l1b.ValueFromLevel1b, l1b=l1b,
                field="solar_zenith", create_args={"sensor_index": 1})
    assert sza.value == approx(l1b.solar_zenith(1).value)
    # A plain function without a channel
    n = build(creator.l1b.ValueFromLevel1b, l1b=l1b,
              field="number_spectrometer")
    assert n == 3


# Origin: plan FT5 (A15, A16)
def test_value_from_level1b_bad_input(lam):
    with pytest.raises(param.ParamError):
        build(creator.l1b.ValueFromLevel1b, l1b=1, field="latitude")
    with pytest.raises(KeyError):
        build(creator.l1b.ValueFromLevel1b, l1b=lam["l1b"])


# Origin: plan FT5 (A15). F0 step 9, bug 40: l1b.py ValueFromLevel1b.create
# did "return param.ParamError(...)" for a field that does not exist,
# so the caller got an exception object as the value instead of an
# error.
def test_value_from_level1b_missing_field(lam):
    with pytest.raises(param.ParamError, match="no_such_field"):
        build(creator.l1b.ValueFromLevel1b, l1b=lam["l1b"],
              field="no_such_field")


# Origin: plan FT5 (A15)
def test_relative_azimuth_from_level1b(lam):
    l1b = lam["l1b"]
    r = build(creator.l1b.RelativeAzimuthFromLevel1b, l1b=l1b)
    assert isinstance(r, rf.ArrayWithUnit_double_1)
    assert r.value.shape == (3,)
    expected = (180 + l1b.sounding_azimuth(0).convert("deg").value
                - l1b.solar_azimuth(0).convert("deg").value) % 360
    assert r.value[0] == approx(expected)


# Origin: plan FT5 (A15)
def test_solar_distance_from_level1b(lam):
    d = build(creator.l1b.SolarDistanceFromL1b, l1b=lam["l1b"],
              constants=lam["constants"])
    assert isinstance(d, rf.ArrayWithUnit_double_1)
    # about 1 AU (September: a little under)
    assert d.convert("m").value / 1.495978707e11 == approx([1.0] * 3, abs=0.03)
    # Without the Doppler shift the distance is the same to the AU
    d2 = build(creator.l1b.SolarDistanceFromL1b, l1b=lam["l1b"],
               constants=lam["constants"], do_doppler_shift=False)
    assert d2.convert("m").value == approx(d.convert("m").value, rel=0.03)


# Origin: plan FT5 (A15)
def test_uncertainty_from_level1b(lam):
    u = build(creator.l1b.UncertaintyFromL1b, l1b=lam["l1b"])
    assert len(u) == 3
    assert isinstance(u[0], rf.ArrayWithUnit_double_1)
    assert u[0].value == approx(lam["l1b"].radiance(0).uncertainty)


# Origin: plan FT5 (A15)
def test_signal_level_from_level1b(lam):
    l1b = lam["l1b"]
    s = build(creator.l1b.SignalLevelFromL1b, l1b=l1b)
    assert s.value.shape == (3,)
    assert s.value[1] == approx(l1b.signal(1).value)
    # With the sample indexes the signal is that of the indexed samples
    s2 = build(creator.l1b.SignalLevelFromL1b, l1b=l1b,
               sample_grid_indexes=[[0, 1, 2]] * 3)
    assert s2.value.shape == (3,)
    assert s2.value[0] == approx(l1b.signal(0, [0, 1, 2]).value)


class AzimuthLevel1b(rf.Level1b):
    "Only the azimuths, one pair for each channel, in degrees, given out in the units"

    def __init__(self, sounding, solar, units):
        super().__init__()
        self.sounding, self.solar, self.units = sounding, solar, units

    def number_spectrometer(self):
        return len(self.units)

    def sounding_azimuth(self, i):
        return rf.DoubleWithUnit(self.sounding[i], "deg").convert(self.units[i])

    def solar_azimuth(self, i):
        return rf.DoubleWithUnit(self.solar[i], "deg").convert(self.units[i])


# Origin: review pass 1 of 2026-12, P15: the values were degrees whatever the
# Level 1B's unit, and labelled with that unit
@pytest.mark.parametrize("units", [["deg"] * 3, ["rad"] * 3, ["rad", "deg", "rad"]])
def test_relative_azimuth_from_level1b_units(units):
    l1b = AzimuthLevel1b([300.0, 10.0, 10.0], [100.0, 170.0, 350.0], units)
    r = build(creator.l1b.RelativeAzimuthFromLevel1b, l1b=l1b)
    assert r.units.name == rf.Unit(units[0]).name
    assert r.convert("deg").value == approx([20.0, 20.0, 200.0])
    assert r[1].convert("deg").value == approx(l1b.relative_azimuth(1).convert("deg").value)
