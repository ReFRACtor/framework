from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_value_from_met(lam):
    v = build(creator.met.ValueFromMet, met=lam["met"],
              field="surface_pressure")
    assert v == lam["met"].surface_pressure
    assert lam["pressure"].surface_pressure_value == approx(v)


# Origin: plan FT5 (A15, A16): the met parameter is type checked
def test_value_from_met_bad_input(lam):
    with pytest.raises(param.ParamError):
        build(creator.met.ValueFromMet, met="not a met", field="windspeed")
    with pytest.raises(KeyError):
        build(creator.met.ValueFromMet, field="windspeed")
