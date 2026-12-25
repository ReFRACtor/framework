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
