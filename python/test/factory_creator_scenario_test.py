from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_scenario_from_l1b(lam):
    s = build(creator.scenario.ScenarioFromL1b, store=lam, l1b=lam["l1b"])
    for k in ("time", "latitude", "solar_zenith", "surface_height",
              "observation_zenith", "observation_azimuth",
              "stokes_coefficient"):
        assert k in s
    assert s["latitude"].value.shape == (3,)
    # The values are also copied into the common store
    c = make(creator.scenario.ScenarioFromL1b, store=lam, l1b=lam["l1b"])
    c.create()
    assert c.common_store["observation_zenith"].value[0] == approx(
        lam["l1b"].sounding_zenith(0).value)
    assert "observation_azimuth" in c.common_store


# Origin: plan FT5 (A15): a mapping of extra names to L1B fields
def test_scenario_from_l1b_instrument_specific_values(lam):
    s = build(creator.scenario.ScenarioFromL1b, l1b=lam["l1b"],
              instrument_specific_values={"sza_again": "solar_zenith"})
    assert s["sza_again"].value == approx(s["solar_zenith"].value)
