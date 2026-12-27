from test_support import *
from test_support.creator_support import *


def geometry(lam):
    return dict(atmosphere=lam["atmosphere"],
                stokes_coefficient=lam["stokes_coefficient"],
                solar_zenith=lam["solar_zenith"],
                observation_zenith=lam["observation_zenith"],
                relative_azimuth=lam["relative_azimuth"])


# Origin: plan FT5 (A15); bug 23 (LidortRt got a method for num_mom)
def test_lidort_rt(lam):
    r = build(creator.rt.LidortRt, num_streams=2, num_mom=5, **geometry(lam))
    assert isinstance(r, rf.LidortRt)
    assert isinstance(r, rf.RadiativeTransfer)
    assert r.number_stream == 2
    assert r.number_moment == 5
    assert r.number_spectrometer == 3
    r = build(creator.rt.LidortRt, num_streams=4, num_mom=6,
              pure_nadir=True, multiple_scattering_only=True,
              use_solar_sources=False, use_thermal_emission=True,
              use_thermal_scattering=False, **geometry(lam))
    assert r.number_stream == 4


# Origin: plan FT5 (A16): the checks of the parameters
def test_lidort_rt_bad_input(lam):
    with pytest.raises(KeyError):
        build(creator.rt.LidortRt, num_streams=2, **geometry(lam))
    with pytest.raises(param.ParamError):
        build(creator.rt.LidortRt, num_streams=2.0, num_mom=5,
              **geometry(lam))
    g = geometry(lam)
    g["atmosphere"] = "an atmosphere"
    with pytest.raises(param.ParamError):
        build(creator.rt.LidortRt, num_streams=2, num_mom=5, **g)


# Origin: plan FT5 (A15)
def test_vlidort_rt(lam):
    r = build(creator.rt.VlidortRt, num_streams=2, num_mom=5, num_stokes=1,
              **geometry(lam))
    assert isinstance(r, rf.VlidortRt)
    assert r.number_stream == 2
    assert r.number_moment == 5
    # three Stokes elements are the default
    r = build(creator.rt.VlidortRt, num_streams=2, num_mom=5,
              **geometry(lam))
    assert isinstance(r, rf.VlidortRt)
    assert r.number_stream == 2


# Origin: plan FT5 (A15)
def test_first_order_rt(lam):
    r = build(creator.rt.FirstOrderRt, num_streams=2, num_mom=5,
              **geometry(lam))
    assert isinstance(r, rf.FirstOrderRt)
    assert isinstance(r, rf.RadiativeTransfer)
    assert r.number_spectrometer == 3


# Origin: plan FT5 (A15)
def test_twostream_rt(lam):
    r = build(creator.rt.TwostreamRt, **geometry(lam))
    assert isinstance(r, rf.TwostreamRt)
    assert r.number_spectrometer == 3
    r = build(creator.rt.TwostreamRt, full_quadrature=False,
              use_thermal_emission=True, **geometry(lam))
    assert isinstance(r, rf.TwostreamRt)


# Origin: plan FT5 (A15)
def test_pca_rt(lam):
    r = build(creator.rt.PCARt, bin_method=0, num_bins=3, num_eofs=2,
              primary_absorber="O2", num_streams=2, num_mom=5,
              **geometry(lam))
    assert isinstance(r, rf.PCARt)
    assert isinstance(r, rf.RadiativeTransfer)


# Origin: plan FT5 (A15); bug 23. LRadRt wraps a LidortRt
def test_lrad_rt(lam):
    r = build(creator.rt.LRadRt, spec_win=lam["spec_win"], num_streams=2,
              num_mom=5, **geometry(lam))
    assert isinstance(r, rf.LRadRt)
    assert isinstance(r, rf.RadiativeTransfer)


# Origin: plan FT5 (A15); bug 23. LsiRt with a two stream low stream RT, a
# LIDORT low stream, and each with LRadRt.
@pytest.mark.parametrize("dedicated,use_lrad", [(True, False), (False, False),
                                               (True, True)])
def test_lsi_rt(lam, dedicated, use_lrad):
    r = build(creator.rt.LsiRt, spec_win=lam["spec_win"],
              lsi_config_file=os.path.join(unit_test_dir,
                                           "lua/example_static_input.h5"),
              num_low_streams=1, num_high_streams=8,
              dedicated_twostream=dedicated, use_lrad=use_lrad,
              **geometry(lam))
    assert isinstance(r, rf.LsiRt)
    low = r.low_stream_radiative_transfer
    if use_lrad:
        assert isinstance(low, rf.LRadRt)
    elif dedicated:
        assert isinstance(low, rf.TwostreamRt)
    else:
        assert isinstance(low, rf.LidortRt)
