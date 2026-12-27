from test_support import *
from refractor.framework.factory import ScenarioFromL1b
from refractor.framework import *

def test_scenerio_from_l1b():
    l1b = ExampleLevel1b(HdfFile(unit_test_data +
                                 "in/common/l1b_example_data.h5"),
                         "2014090915251774")
    t = ScenarioFromL1b({})
    t.common_store["l1b"] = l1b
    s = t.create()
    expected = ArrayWithUnit_double_1([-25.049287796020508,
                                       -25.048643112182617,
                                       -25.047758102416992], "Degrees")
    assert s["longitude"] == approx(expected)


example_config_names = ["lambertian", "coxmunk", "coxmunk_lambertian",
                        "brdf_veg", "brdf_soil", "two_broadener",
                        "fluorescence", "rayleigh_only"]

def example_config(name):
    pytest.importorskip("h5py")    # the example configurations read with it
    from refractor.framework.executor import load_config_module, find_config_function
    fname = os.path.join(os.path.dirname(__file__),
                         f"../../test/unit/config/{name}_example_config.py")
    return find_config_function(load_config_module(fname))()

# Origin: plan F0 step 6a (brought forward to FT), bug list row 23. The
# LsiRt creator passed a method where LidortRt wants the number of
# moments, so every example configuration, and the script that makes
# the configuration fixtures from them, failed in process_config.
@pytest.mark.parametrize("name", example_config_names)
def test_example_config_builds(name):
    from refractor.framework.factory import process_config
    c = process_config(example_config(name))
    # LsiRt, except rayleigh_only's LRadRt
    assert isinstance(c.radiative_transfer, RadiativeTransfer)
    sv = c.retrieval.state_vector
    sv.update_state(c.retrieval.initial_guess)
    assert sv.state.shape[0] > 0
    assert sv.state.shape[0] == c.retrieval.initial_guess.shape[0]

# Origin: plan F0 step 6a, bug list row 23. The low stream LIDORT of
# LsiRt gets at least 3 moments (the least LIDORT allows; the creator
# had min for max), the high stream LIDORT the most it was built for.
def test_lsi_rt_creator_moments():
    from refractor.framework.factory import process_config
    cfg = example_config("lambertian")
    cfg["radiative_transfer"]["use_lrad"] = False
    cfg["radiative_transfer"]["dedicated_twostream"] = False
    c = process_config(cfg)
    low = c.radiative_transfer.low_stream_radiative_transfer
    # The high stream RT comes inside an HresWrapper
    high = c.radiative_transfer.high_stream_radiative_transfer.rt
    assert isinstance(low, LidortRt)
    assert low.number_stream == 1
    assert low.number_moment == 3
    assert high.number_stream == 8
    assert high.number_moment == Lidort_Pars.instance().maxmoments_input()

# Origin: plan F0 step 6a, found by regenerating the configuration
# fixtures (bug list row 36). AlbedoFromSignalLevel took the solar
# distance to be in meters (2022-07), but SolarDistanceFromL1b gives AU,
# so the albedo initial guess came out as about 5e-24 instead of the
# 0.11 the committed fixtures hold. The distance is now converted
# through its units; meters and AU give the same albedo.
def test_albedo_from_signal_level_solar_distance_units():
    from refractor.framework.factory import creator
    def albedo(dist):
        t = creator.ground.AlbedoFromSignalLevel({
            "signal_level": ArrayWithUnit_double_1([1e19, 1e19],
                                                   "W / m^2"),
            "solar_zenith": ArrayWithUnit_double_1([30.0, 30.0], "deg"),
            "solar_strength": np.array([4.87e21, 2.096e21]),
            "solar_distance": dist,
            "stokes_coefficient": np.array([[1.0, 0, 0], [0.5, 0, 0]]),
            "num_channels": 2})
        return t.create()
    au = 149597870691
    a_au = albedo(ArrayWithUnit_double_1([1.0, 1.0], Unit("AU", au * Unit("m"))))
    a_m = albedo(ArrayWithUnit_double_1([au, au], "m"))
    a_scalar = albedo(DoubleWithUnit(au, "m"))
    expected = np.pi * 1e19 / (np.cos(np.deg2rad(30.0)) *
                               np.array([4.87e21, 0.5 * 2.096e21]))
    assert a_au[:, 0] == approx(expected)
    assert a_m[:, 0] == approx(expected)
    assert a_scalar[:, 0] == approx(expected)

# Origin: plan F0 step 6a, bug list row 36. The lambertian example's
# albedo initial guess is what the committed fixture holds.
def test_example_config_albedo_initial_guess():
    from refractor.framework.factory import process_config
    c = process_config(example_config("lambertian"))
    g = c.retrieval.initial_guess
    assert g[[35, 37, 39]] == approx([1.13683910228556451e-01,
                                      1.01678920635929579e-01,
                                      8.09000890617851548e-02], rel=1e-12)


# Origin: F0 step 9, bug 168. AerosolOptical declared reference_wn as
# Scalar(int) with a float default, so a configuration that set the
# wavenumber got a ParamError while the default was never checked. Every
# default of every creator in the package passes its parameter's own check.
def test_creator_defaults_pass_their_check():
    import importlib
    import inspect
    import pkgutil

    from refractor.framework import factory
    from refractor.framework.factory import creator, param
    bad = []
    count = 0
    for m in pkgutil.walk_packages(factory.__path__,
                                   "refractor.framework.factory."):
        mod = importlib.import_module(m.name)
        for _, cls in inspect.getmembers(mod, inspect.isclass):
            if (not issubclass(cls, creator.base.Creator) or
                cls.__module__ != mod.__name__):
                continue
            for a in dir(cls):
                v = getattr(cls, a)
                if isinstance(v, param.ConfigParam) and v.default is not None:
                    count += 1
                    try:
                        v.check_type(v.default)
                    except param.ParamError as e:
                        bad.append(f"{cls.__name__}.{a}: {e}")
    assert count > 50
    assert bad == []
