from test_support import *
from test_support.creator_support import *


@pytest.mark.parametrize("cls,rf_cls", [
    (creator.rayleigh.RayleighYoung, rf.RayleighYoung),
    (creator.rayleigh.RayleighBodhaine, rf.RayleighBodhaine)])
# Origin: plan FT5 (A15)
def test_rayleigh(lam, cls, rf_cls):
    r = build(cls, pressure=lam["pressure"], altitude=lam["altitude"],
              constants=lam["constants"])
    assert isinstance(r, rf_cls)
    assert isinstance(r, rf.Rayleigh)
    assert r.optical_depth_each_layer(13000.0, 0).value.shape == (
        lam["pressure"].number_layer,)


@pytest.mark.parametrize("cls", [creator.rayleigh.RayleighYoung,
                                 creator.rayleigh.RayleighBodhaine])
# Origin: plan FT5 (A16)
def test_rayleigh_missing_constants(lam, cls):
    with pytest.raises(KeyError):
        build(cls, pressure=lam["pressure"], altitude=lam["altitude"])
