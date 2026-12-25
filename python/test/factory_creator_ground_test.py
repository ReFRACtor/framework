import h5py

from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15). F0 step 9, bug 43: ground.py
# BrdfIndexes.weight_indexes was a classmethod (cls, brdf_type) whose body
# used "self", so any call raised NameError.
def test_brdf_indexes_weight_indexes():
    for brdf_type, cls in ((0, rf.GroundBrdfSoil),
                           (creator.ground.BrdfTypeOption.vegetation,
                            rf.GroundBrdfVeg)):
        assert creator.ground.BrdfIndexes.weight_indexes(brdf_type) == \
            (cls.BRDF_WEIGHT_INTERCEPT_INDEX, cls.BRDF_WEIGHT_SLOPE_INDEX)
    with pytest.raises(param.ParamError, match="Unknown BRDF"):
        creator.ground.BrdfIndexes.weight_indexes(5)


# Origin: plan FT5 (A15). A spectral window given in a wavelength unit
# instead of sample indexes. F0 step 9, bug 44: ground.py retrieved_indexes
# converted win_val_1 and win_val_2 (already floats after the first
# ".convert_wave(...).value") a second time, so AttributeError.
# The grid's points are 0.7 + i * 1.4 / 39 microns: each window gets the
# points inside it and the one below it, {1}, {25} and {37, 38}. The same
# windows in wavenumbers (the two ends in the other order once converted)
# get the same points.
@pytest.mark.parametrize("ranges,units", [
    ([[[0.76, 0.77]], [[1.6, 1.62]], [[2.04, 2.07]]], "micron"),
    ([[[1e4 / 0.76, 1e4 / 0.77]], [[1e4 / 1.6, 1e4 / 1.62]],
      [[1e4 / 2.04, 1e4 / 2.07]]], "cm^-1")])
def test_ground_piecewise_wavelength_windows(lam, ranges, units):
    win = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(
        np.array(ranges), units))
    win.dispersion = lam["dispersion"]
    grid = rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 40), "micron")
    c = make(creator.ground.GroundLambertianPiecewise, grid=grid,
             spec_win=win, albedo=np.full(40, 0.2))
    assert sorted(c.retrieved_indexes(np.full(40, 0.2))) == [1, 25, 37, 38]


# Origin: plan FT5 (A16). F0 step 9, bug 45: ground.py
# GroundPiecewise.retrieved_indexes raised its "grid is insufficient"
# ParamError only when both bisected indexes were 0, which is not the case
# for a grid that lies wholly below or above a window (the indexes are then
# len(grid)-1 or -1), so the creator silently returned indexes of the wrong
# points (or none).
@pytest.mark.parametrize("lo,hi", [(0.1, 0.2), (3.0, 4.0)])
def test_ground_piecewise_grid_too_short(lam, lo, hi):
    grid = rf.ArrayWithUnit_double_1(np.linspace(lo, hi, 5), "micron")
    with pytest.raises(param.ParamError, match="insufficient"):
        build(creator.ground.GroundLambertianPiecewise, grid=grid,
              spec_win=lam["spec_win"], albedo=np.full(5, 0.2))
