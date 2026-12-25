from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15). F0 step 9, bug 48: forward_model.py
# FluorescenceEffect.create raised "ParamError", which is not imported in
# forward_model.py (it is param.ParamError), so a channel index beyond
# num_channels was a NameError.
def test_fluorescence_effect_channel_out_of_range(lam):
    with pytest.raises(param.ParamError, match="Channel index 5 exceeds"):
        build(creator.forward_model.FluorescenceEffect,
              coefficients=np.array([1e-3, 0.0]),
              reference_point=lam["band_reference"],
              cov_unit=rf.Unit("W / m^2 / sr / micron"), which_channels=[5],
              atmosphere=lam["atmosphere"],
              observation_zenith=lam["observation_zenith"],
              stokes_coefficient=lam["stokes_coefficient"], num_channels=3)


# Origin: plan FT5 (A15, A17). F0 step 9, bug 50: forward_model.py
# OssForwardModel.ground_flags assigned emiss_flags and refl_flags only
# inside "if ground in retrieval_components", and returned them
# unconditionally, so a ground that is not retrieved was an
# UnboundLocalError (OSS does allow a fixed ground).
def test_oss_forward_model_creator_ground_flags_not_retrieved(lam):
    gp = rf.GroundLambertianPiecewise(
        rf.ArrayWithUnit_double_1(np.linspace(0.7, 2.1, 5), "micron"),
        np.full(5, 0.2), rf.StateMappingLinear())
    c = make(creator.forward_model.OssForwardModel, ground=gp)
    emiss, refl = c.ground_flags([])
    assert emiss.dtype == int and refl.dtype == int
    assert len(emiss) == 0 and len(refl) == 0
    # retrieved: a flag for each of the reflectance's points
    emiss, refl = c.ground_flags([gp])
    assert len(emiss) == 0
    assert list(refl) == [1] * 5
