from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15). F0 step 9, bug 49: cloud.py
# GroundWithCloudHandling.create passed the cloud albedo (a float) where the
# C++ constructor takes the cloud ground (Ground_clear, Ground_cloud,
# Do_cloud), so the creator, and AtmosphereWithCloudHandling, which uses it,
# raised TypeError. The cloud ground is a Lambertian surface of the fixed
# albedo in each channel, not retrieved.
def test_ground_with_cloud_handling(lam):
    g = build(creator.cloud.GroundWithCloudHandling, store=lam,
              ground_clear=lam["ground"], cloud_albedo=0.8)
    assert isinstance(g, rf.GroundWithCloudHandling)
    assert isinstance(g, rf.Ground)
    assert g.ground_clear is not None and not g.do_cloud
    for chan in range(3):
        wn = 1e4 / lam["band_reference"].value[chan]
        clear = lam["ground"].surface_parameter(wn, chan).value
        assert g.surface_parameter(wn, chan).value == approx(clear)
        g.do_cloud = True
        assert g.surface_parameter(wn, chan).value == approx([0.8])
        g.do_cloud = False
    # the cloud albedo is not a state vector element
    sv = rf.StateVector()
    sv.add_observer(g.ground_cloud)
    assert sv.observer_claimed_size == 0


# Origin: plan FT5 (A15): the atmosphere creator that wraps the pressure and
# the ground. bug 49 (the ground part)
def test_atmosphere_with_cloud_handling(lam):
    a = build(creator.cloud.AtmosphereWithCloudHandling, store=lam,
              pressure=lam["pressure"], temperature=lam["temperature"],
              altitude=lam["altitude"], absorber=lam["absorber"],
              relative_humidity=lam["relative_humidity"],
              ground=lam["ground"], aerosol=lam["aerosol"],
              constants=lam["constants"], cloud_pressure_level=50000.0,
              cloud_albedo=0.8)
    assert isinstance(a, rf.AtmosphereStandard)
    assert isinstance(a.pressure, rf.PressureWithCloudHandling)
    assert isinstance(a.ground, rf.GroundWithCloudHandling)
