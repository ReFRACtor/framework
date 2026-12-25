from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15). F0 step 9, bug 20: mapping.py called
# rf.StateMappingInerpolate*, which is misspelled, so the four
# interpolate mapping creators raised AttributeError.
@pytest.mark.parametrize("cls,rf_cls", [
    (creator.mapping.InterpolateLinearLinear, rf.StateMappingInterpolateLinearLinear),
    (creator.mapping.InterpolateLogLinear, rf.StateMappingInterpolateLogLinear),
    (creator.mapping.InterpolateLogLog, rf.StateMappingInterpolateLogLog),
    (creator.mapping.InterpolateLinearLog, rf.StateMappingInterpolateLinearLog)])
def test_interpolate_mappings(lam, cls, rf_cls):
    m = build(cls, pressure_to=lam["pressure"], pressure_from=lam["pressure"])
    assert type(m) is rf_cls
