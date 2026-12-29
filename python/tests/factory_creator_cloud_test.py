from refractor.framework.factory import process_config
from test_support import *
from test_support.creator_support import *


def forward_model_cfg(lam):
    doppler = build(creator.instrument.InstrumentDoppler,
                    relative_velocity=lam["relative_velocity"],
                    num_channels=3)
    effects = build(creator.forward_model.SpectrumEffectList,
                    effects=["d"], num_channels=3, d=doppler)
    return dict(instrument=lam["instrument"], spec_win=lam["spec_win"],
                radiative_transfer=lam["radiative_transfer"],
                spectrum_sampling=lam["spectrum_sampling"],
                spectrum_effect=effects)


# Origin: plan FT5 (A15)
def test_pressure_with_cloud_handling(lam):
    p = build(creator.cloud.PressureWithCloudHandling,
              pressure_clear=lam["pressure"], cloud_pressure_level=50000.0)
    assert isinstance(p, rf.PressureWithCloudHandling)
    assert isinstance(p, rf.Pressure)
    assert p.surface_pressure_value == approx(lam["pressure"].surface_pressure_value)
    with pytest.raises(param.ParamError):
        build(creator.cloud.PressureWithCloudHandling,
              pressure_clear=lam["pressure"], cloud_pressure_level=500)


# Origin: plan FT5 (A15). F0 step 9, bug 49: cloud.py
# GroundWithCloudHandling.create passed the cloud albedo (a float) where the
# C++ constructor takes the cloud ground (Ground_clear, Ground_cloud,
# Do_cloud), so the creator, and AtmosphereWithCloudHandling, which uses it,
# raised TypeError. The cloud ground is a Lambertian surface of the fixed
# albedo in each channel, not retrieved.
def test_ground_with_cloud_handling(lam):
    g = build(creator.cloud.GroundWithCloudHandling, store=lam,
              ground_clear=lam["ground"], cloud_albedo=0.8)
    assert isinstance(g, rf.GroundWithCloudHandling)
    assert isinstance(g, rf.Ground)
    assert g.ground_clear is not None and not g.do_cloud
    for chan in range(3):
        wn = 1e4 / lam["band_reference"].value[chan]
        clear = lam["ground"].surface_parameter(wn, chan).value
        assert g.surface_parameter(wn, chan).value == approx(clear)
        g.do_cloud = True
        assert g.surface_parameter(wn, chan).value == approx([0.8])
        g.do_cloud = False
    # the cloud albedo is not a state vector element
    sv = rf.StateVector()
    sv.add_observer(g.ground_cloud)
    assert sv.observer_claimed_size == 0


# Origin: plan FT5 (A16)
def test_ground_with_cloud_handling_bad_input(lam):
    with pytest.raises(param.ParamError):
        build(creator.cloud.GroundWithCloudHandling,
              ground_clear="no", cloud_albedo=0.8)


# Origin: plan FT5 (A15): the atmosphere creator that wraps the pressure and
# the ground. bug 49 (the ground part)
def test_atmosphere_with_cloud_handling(lam):
    a = build(creator.cloud.AtmosphereWithCloudHandling, store=lam,
              pressure=lam["pressure"], temperature=lam["temperature"],
              altitude=lam["altitude"], absorber=lam["absorber"],
              relative_humidity=lam["relative_humidity"],
              ground=lam["ground"], aerosol=lam["aerosol"],
              constants=lam["constants"], cloud_pressure_level=50000.0,
              cloud_albedo=0.8)
    assert isinstance(a, rf.AtmosphereStandard)
    assert isinstance(a.pressure, rf.PressureWithCloudHandling)
    assert isinstance(a.ground, rf.GroundWithCloudHandling)


# Origin: plan FT5 (A15)
def test_forward_model_with_cloud_handling_bad_input(lam):
    with pytest.raises(KeyError):
        build(creator.cloud.ForwardModelWithCloudHandling,
              **forward_model_cfg(lam))
    with pytest.raises(param.ParamError):
        build(creator.cloud.ForwardModelWithCloudHandling,
              cloud_fraction=1, **forward_model_cfg(lam))


# Origin: review pass 1 of 2026-12, P16: the constructor put its wrappers in
# the caller's dictionary, so a second creator wrapped the wrappers
def test_atmosphere_with_cloud_handling_keeps_the_configuration(lam):
    config = {"pressure": lam["pressure"], "ground": lam["ground"], "cloud_pressure_level": 50000.0, "cloud_albedo": 0.8}
    before = dict(config)
    for _ in range(2):
        creator.cloud.AtmosphereWithCloudHandling(config, common_store=dict(lam))
        assert config.keys() == before.keys()
        assert all(config[k] is before[k] for k in before)


def cloud_config(cloud_fraction):
    config = example_config("lambertian")
    config["atmosphere"].update(creator=creator.cloud.AtmosphereWithCloudHandling,
                                cloud_pressure_level=50000.0, cloud_albedo=0.8)
    config["forward_model"].update(creator=creator.cloud.ForwardModelWithCloudHandling,
                                   cloud_fraction=cloud_fraction)
    # A few points of the first channel on a coarse grid, to be quick. They and
    # the ILS (narrowed) are inside the A band of the reduced ABSCO tables,
    # 13139.14 to 13149.13 cm^-1.
    config["radiative_transfer"]["num_high_streams"] = 4
    config["spectrum_sampling"]["high_res_spacing"] = rf.DoubleWithUnit(0.5, "cm^-1")
    window = config["spec_win"]["window_ranges"]["value"].copy()
    window[0, 0, :] = [180, 186]
    config["spec_win"]["window_ranges"]["value"] = window
    config["instrument"]["ils_half_width"]["value"] = np.array([0.00006, 0.00108, 0.0014])
    return config


# Origin: review pass 1 of 2026-12, V1 with DC1: the creator gave the forward
# model no object to switch, so it calculated the clear scene twice and the
# cloud had no effect. The profiles are at the levels of the clear pressure,
# which has more levels than the cloudy one.
def test_cloud_changes_the_radiance():
    config = process_config(cloud_config(0.3))
    fm = config.forward_model
    assert isinstance(fm, rf.ForwardModelWithCloudHandling)
    # bug 28: the grid is an attribute of the Python object only
    assert fm.spectral_grid.number_spectrometer == 3
    switched = list(fm.cloud_handling_vector())
    assert len(switched) == 2
    assert {type(o) for o in switched} == {rf.PressureWithCloudHandling, rf.GroundWithCloudHandling}
    pressure = config.atmosphere.pressure
    clear_levels = pressure.number_level

    mixed = fm.radiance(0, True).spectral_range.data
    assert not pressure.do_cloud
    fm.set_do_cloud(True)
    assert pressure.number_level < clear_levels
    cloudy = fm.underlying_forward_model.radiance(0, True).spectral_range.data
    fm.set_do_cloud(False)
    clear = fm.underlying_forward_model.radiance(0, True).spectral_range.data

    assert len(mixed) > 0
    # The cloud is far brighter than the ground
    assert (cloudy > 1.2 * clear).all()
    assert mixed == approx(0.3 * cloudy + 0.7 * clear, rel=1e-10)


# Origin: review pass 1 of 2026-12, V1
def test_cloud_fraction_without_a_cloud(lam):
    with pytest.raises(creator.base.CreatorError, match="no object that handles clouds"):
        build(creator.cloud.ForwardModelWithCloudHandling, cloud_fraction=0.3, **forward_model_cfg(lam))
