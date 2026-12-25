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


example_config_names = ["lambertian", "coxmunk", "coxmunk_lambertian",
                        "brdf_veg", "brdf_soil", "two_broadener",
                        "fluorescence", "rayleigh_only"]

def example_config(name):
    from refractor.framework import load_config_module, find_config_function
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
