from test_support import *
from test_support.creator_support import *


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
