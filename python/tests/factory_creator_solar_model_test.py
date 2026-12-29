from test_support import *
from test_support.creator_support import *

solar_file = "${abs_top_srcdir}/input/common/input/l2_solar_model.h5"


def doppler(lam):
    return build(creator.solar_model.SolarDopplerShiftPolynomial,
                 time=lam["time"], latitude=lam["latitude"],
                 solar_zenith=lam["solar_zenith"],
                 solar_azimuth=lam["solar_azimuth"],
                 surface_height=lam["surface_height"],
                 constants=lam["constants"], num_channels=3)


# Origin: plan FT5 (A15)
def test_solar_doppler_shift_polynomial(lam):
    d = doppler(lam)
    assert len(d) == 3
    assert isinstance(d[0], rf.SolarDopplerShiftPolynomial)
    assert isinstance(d[0], rf.SolarDopplerShift)
    # about 1 AU
    assert d[0].solar_distance.convert("m").value == approx(1.496e11,
                                                           rel=0.03)


# Origin: plan FT5 (A15)
def test_solar_doppler_shift_polynomial_from_l1b(lam):
    d = build(creator.solar_model.SolarDopplerShiftPolynomialFromL1b,
              l1b=lam["l1b"], num_channels=3)
    assert len(d) == 3
    assert isinstance(d[0], rf.SolarDopplerShiftPolynomial)


# Origin: plan FT5 (A15)
def test_solar_doppler_shift_distance_velocity():
    d = build(creator.solar_model.SolarDopplerShiftDistanceVelocity,
              solar_distance=rf.DoubleWithUnit(1.496e11, "m"),
              solar_velocity=rf.DoubleWithUnit(100.0, "m/s"), num_channels=3)
    assert len(d) == 3
    assert isinstance(d[0], rf.SolarDopplerShiftDistanceVelocity)
    assert d[0].solar_distance.value == approx(1.496e11)
    with pytest.raises(param.ParamError):
        build(creator.solar_model.SolarDopplerShiftDistanceVelocity,
              solar_distance=1.496e11,
              solar_velocity=rf.DoubleWithUnit(100.0, "m/s"), num_channels=3)


# Origin: plan FT5 (A15)
def test_solar_absorption_and_continuum_tables():
    a = build(creator.solar_model.SolarAbsorptionTable,
              solar_data_file=solar_file, num_channels=3)
    c = build(creator.solar_model.SolarContinuumTable,
              solar_data_file=solar_file, num_channels=3)
    assert len(a) == 3 and len(c) == 3
    assert isinstance(a[0], rf.SolarAbsorptionTable)
    assert isinstance(a[0], rf.SolarAbsorptionSpectrum)
    assert isinstance(c[0], rf.SolarContinuumTable)
    assert isinstance(c[0], rf.SolarContinuumSpectrum)
    c = build(creator.solar_model.SolarContinuumTable,
              solar_data_file=solar_file, convert_from_photon=True,
              num_channels=1)
    assert len(c) == 1


# Origin: plan FT5 (A15)
def test_solar_absorption_and_continuum(lam):
    a = build(creator.solar_model.SolarAbsorptionTable,
              solar_data_file=solar_file, num_channels=3)
    c = build(creator.solar_model.SolarContinuumTable,
              solar_data_file=solar_file, num_channels=3)
    s = build(creator.solar_model.SolarAbsorptionAndContinuum,
              doppler=doppler(lam), absorption=a, continuum=c)
    assert len(s) == 3
    assert isinstance(s[0], rf.SolarAbsorptionAndContinuum)
    assert isinstance(s[0], rf.SolarModel)
    with pytest.raises(param.ParamError):
        build(creator.solar_model.SolarAbsorptionAndContinuum,
              doppler=doppler(lam), absorption=[1, 2, 3], continuum=c)


def write_solar_file(path, scale=1.0):
    np.savetxt(path, np.column_stack([np.linspace(750.0, 780.0, 31),
                                      scale * np.linspace(1.0, 2.0, 31)]))


# Origin: plan FT5 (A15): one file per channel, or one file for all
def test_solar_reference_spectrum_ascii_file(lam, tmp_path):
    f1, f2 = tmp_path / "a.dat", tmp_path / "b.dat"
    write_solar_file(f1)
    write_solar_file(f2, 2.0)
    s = build(creator.solar_model.SolarReferenceSpectrumAsciiFile,
              solar_data_files=[str(f1), str(f2)], domain_units="nm",
              range_units="W / m^2 / micron", num_channels=2)
    assert len(s) == 2
    assert isinstance(s[0], rf.SolarReferenceSpectrum)
    assert isinstance(s[0], rf.SolarModel)
    # a single file is used for every channel's doppler shift
    s = build(creator.solar_model.SolarReferenceSpectrumAsciiFile,
              solar_data_files=[str(f1)], doppler=doppler(lam),
              domain_units="nm", range_units="W / m^2 / micron",
              num_channels=3)
    assert len(s) == 3


# Origin: plan FT5 (A15, A16): the grid and the irradiance as one value for
# all channels or one per channel, and the count check
def test_solar_reference_spectrum(lam):
    grid = rf.ArrayWithUnit_double_1(np.linspace(750.0, 780.0, 31), "nm")
    irr = rf.ArrayWithUnit_double_1(np.linspace(1.0, 2.0, 31),
                                    "W / m^2 / micron")
    s = build(creator.solar_model.SolarReferenceSpectrum, grid=grid,
              irradiance=irr, num_channels=3, doppler=doppler(lam))
    assert len(s) == 3
    assert isinstance(s[0], rf.SolarReferenceSpectrum)
    s = build(creator.solar_model.SolarReferenceSpectrum, grid=[grid] * 2,
              irradiance=[irr] * 2, num_channels=2)
    assert len(s) == 2
    with pytest.raises(param.ParamError, match="must have 3 values"):
        build(creator.solar_model.SolarReferenceSpectrum, grid=[grid] * 2,
              irradiance=irr, num_channels=3)


# Origin: plan FT5 (A16): normalize_input accepts a list or one array
def test_solar_reference_spectrum_normalize_input():
    c = make(creator.solar_model.SolarReferenceSpectrum)
    grid = rf.ArrayWithUnit_double_1(np.linspace(750.0, 780.0, 3), "nm")
    assert len(c.normalize_input("grid", grid, 4)) == 4
    with pytest.raises(param.ParamError, match="Unhandled"):
        c.normalize_input("grid", 5, 4)


# Origin: review pass 1 of 2026-12, P23: the longer of the lists was cut, and a
# missing doppler was replaced by a file name
def test_solar_model_different_lengths(lam, tmp_path):
    a = build(creator.solar_model.SolarAbsorptionTable, solar_data_file=solar_file, num_channels=3)
    c = build(creator.solar_model.SolarContinuumTable, solar_data_file=solar_file, num_channels=2)
    with pytest.raises(param.ParamError, match="differ"):
        build(creator.solar_model.SolarAbsorptionAndContinuum, doppler=doppler(lam), absorption=a, continuum=c)
    fname = tmp_path / "a.dat"
    write_solar_file(fname)
    with pytest.raises(param.ParamError, match="more solar_data_files"):
        build(creator.solar_model.SolarReferenceSpectrumAsciiFile, solar_data_files=[str(fname)] * 3,
              doppler=doppler(lam)[:2], domain_units="nm", range_units="W / m^2 / micron", num_channels=3)
    grid = rf.ArrayWithUnit_double_1(np.linspace(750.0, 780.0, 31), "nm")
    irr = rf.ArrayWithUnit_double_1(np.linspace(1.0, 2.0, 31), "W / m^2 / micron")
    with pytest.raises(param.ParamError, match="2 doppler objects for 3 channels"):
        build(creator.solar_model.SolarReferenceSpectrum, grid=grid, irradiance=irr, num_channels=3,
              doppler=doppler(lam)[:2])
