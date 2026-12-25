from test_support import *
from test_support.creator_support import *


eof_file = os.path.join(unit_test_dir, "in/eof/eof.h5")


# Origin: plan FT5 (A15). F0 step 9, bug 46: instrument.py
# EmpiricalOrthogonalFunction.create built the object in the
# scale_uncertainty=False branch into "eof_obj" and never returned it, so
# the creator returned None.
def test_empirical_orthogonal_function(lam):
    e = build(creator.instrument.EmpiricalOrthogonalFunction,
              scale_factors=np.array([1.0, 2.0, 3.0]), eof_file=eof_file,
              hdf_group="Instrument/EmpiricalOrthogonalFunction",
              sounding_number=0, order=1,
              create_args={"sensor_index": 1, "channel_name": "WC-Band"})
    assert isinstance(e, rf.EmpiricalOrthogonalFunction)
    assert e.scale == 2.0
    assert e.order == 1
    assert e.hdf_group_name == "Instrument/EmpiricalOrthogonalFunction"


# Origin: plan FT5 (A15). F0 step 9, bug 47: instrument.py
# RadianceScaling.create called self.desc_band_name(), which is not a
# parameter of the creator, so every call raised AttributeError (and
# band_name was not used after).
def test_radiance_scaling(lam):
    r = build(creator.instrument.RadianceScaling,
              scaling_params=np.array([[1.0, 0.0], [1.1, 0.2], [1.2, 0.3]]),
              band_reference=lam["band_reference"],
              create_args={"sensor_index": 1, "channel_name": "WC-Band"})
    assert isinstance(r, rf.RadianceScalingSvFit)
    assert r.radiance_scaling_coeff == approx([1.1, 0.2])
    assert r.state_vector_name_i(0).startswith("Radiance Scaling WC-Band")
