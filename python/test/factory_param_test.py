from test_support import *
from test_support.creator_support import creator, param, rf, np, pytest


# Origin: plan FT5 (A16). F0 step 9, bug 52: param.py Array.check_type
# (and ArrayWithUnit.check_type) tested "isinstance(value.dtype,
# self.dtype)", a numpy dtype instance against a type such as np.float64 or
# float, which is never true, so the dtype argument refused every array.
def test_array_dtype():
    awu = rf.ArrayWithUnit_double_1(np.zeros(3), "m")
    for dtype in (np.float64, float, np.floating):
        param.Array(dtype=dtype).check_type(np.zeros(3))
        param.ArrayWithUnit(dtype=dtype).check_type(awu)
    param.Array(dtype=np.integer).check_type(np.zeros(3, dtype=np.int32))
    param.Array(dtype=bool).check_type(np.zeros(3, dtype=bool))
    # and an array of another type is still refused
    with pytest.raises(param.ParamError, match="does not match"):
        param.Array(dtype=np.float64).check_type(np.zeros(3, dtype=int))
    with pytest.raises(param.ParamError, match="does not match"):
        param.Array(dtype=np.integer).check_type(np.zeros(3))
    with pytest.raises(param.ParamError, match="does not match"):
        param.ArrayWithUnit(dtype=np.integer).check_type(awu)
